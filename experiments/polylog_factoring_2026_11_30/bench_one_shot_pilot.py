"""Costed one-time CADO polynomial selection with interleaved same-core controls."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import resource
import subprocess
import sys
from time import process_time, sleep

from flint import fmpz_poly
from rsa120_rows import Rows
from bench_rsa120_budget import write_json

BUDGET = 360
CLK = os.sysconf('SC_CLK_TCK')
LABELS = ('A','B','C')


def child_cpu():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime


def used_cpu():
    return child_cpu() + process_time()


def check_window(path, count, upper=None):
    data = path.read_bytes()
    # LAS logs a second 'Now sieving' header when it retries a bucket overflow.
    pushed = re.search(rb"# Discarded \d+ special-q's out of (\d+) pushed",data)
    assert pushed and int(pushed[1])==count
    if upper is not None:
        starts = re.findall(rb'# Now sieving side-1 q=(\d+);',data)
        assert starts and max(map(int,starts)) < upper


def execute(command, remaining=None):
    """Measure parent and child CPU. Enforce a cumulative budget within a clock tick or two."""
    before, child_before = used_cpu(), child_cpu()
    with subprocess.Popen(list(map(str,command)), stdout=subprocess.DEVNULL,
                          stderr=subprocess.PIPE) as proc:
        interrupted = False
        if remaining is not None:
            stat = Path(f'/proc/{proc.pid}/stat')
            while proc.poll() is None:
                # comm is parenthesized; utime/stime are fields 14 and 15.
                fields = stat.read_text().rsplit(')',1)[1].split()
                live = (int(fields[11])+int(fields[12]))/CLK
                left = remaining-(used_cpu()-before+live)
                if left <= 0:
                    proc.kill()
                    interrupted = True
                    break
                sleep(min(.12,max(.003,left*.4)))
        _, err = proc.communicate()
        if proc.returncode and not interrupted:
            raise RuntimeError(err.decode(errors='replace')[-2000:])
    return dict(cpu=used_cpu()-before,native_cpu=child_cpu()-child_before,partial=interrupted)


def settings(directory, digits):
    raw = dict(line.split(' = ',1) for line in
               (directory/f'c{digits}.parameters_snapshot.0').read_text().splitlines()
               if ' = ' in line)
    names = ('I','lim0','lim1','lpb0','lpb1','qmin','sieve.qrange','sieve.lambda0',
             'sieve.lambda1','sieve.mfb0','sieve.mfb1','sieve.ncurves0','sieve.ncurves1')
    return {key.split('.')[-1]:raw['tasks.'+key] for key in names}


def candidates(lib, folder, digits):
    sys.path.insert(0,str(lib/'scripts'))
    from cadofactor.cadotask import Polynomials
    default = Polynomials((folder/f'c{digits}.poly').read_text().splitlines())
    pool = []
    for path in sorted(folder.glob(f'c{digits}.poly.*')):
        if path.suffix[1:].isdigit():
            obj = Polynomials(path.read_text().splitlines())
            assert obj.n == default.n and obj.MurphyF > 0
            pool.append((path,obj))
    pool.sort(key=lambda x:(-x[1].MurphyF,x[1]!=default,x[0].name))
    selected = {}
    for path,obj in pool:
        if any(obj==v['obj'] for v in selected.values()):
            continue
        f,g = list(obj.get_polynomial(1)),list(obj.get_polynomial(0))
        bad = abs(int(fmpz_poly(f).discriminant())*f[-1]*g[-1])
        selected[LABELS[len(selected)]] = dict(path=path,obj=obj,bad=bad)
        if len(selected)==3:
            break
    assert len(selected)==3 and selected['A']['obj']==default
    return selected


class Trial:
    def __init__(self,lib,case,digits,index):
        self.lib, self.case, self.index = lib,case,index
        self.cfg = settings(case/'poly',digits)
        self.limits = tuple(int(self.cfg['lim'+s]) for s in ('0','1'))
        self.qmin, self.step = int(self.cfg['qmin']),int(self.cfg['qrange'])
        self.pool = candidates(lib,case/'poly',digits)
        self.dest = case/'trial'
        self.dest.mkdir()
        self.ledger = (self.dest/'events.jsonl').open('w',buffering=1)
        self.jobs = []
        self.costs = dict(default=0.,pilot=0.)
        self.fb = {}
        self.picked = 'A'
        self.pilot_cost = {}
        self.pilot_scores = {}

    def emit(self,event,**values):
        self.ledger.write(json.dumps(dict(event=event,**values))+'\n')

    def rows(self,label):
        return Rows(self.pool[label]['bad'],limits=self.limits)

    def makefb(self,arm,label):
        path = self.dest/f'{arm}-{label}.fb'
        cmd = [self.lib/'sieve/makefb','-poly',self.pool[label]['path'],'-side','1','-lim',
               self.cfg['lim1'],'-maxbits',self.cfg['I'],'-t','1','-out',path]
        timer = execute(cmd)
        self.fb[arm,label] = path
        self.costs[arm] += timer['cpu']
        self.emit('factor_base',arm=arm,poly=label,**timer)

    def sieve(self,arm,label,q,phase,nq=None):
        fb_arm = 'pilot' if phase=='withheld' else arm
        path = self.dest/f'{phase}-{arm}-{label}-{q}.rels'
        cfg=self.cfg
        cmd = [self.lib/'sieve/las','-t','1','-sqside','1','-poly',self.pool[label]['path'],
               '-fb1',self.fb[fb_arm,label],'-q0',q,'-out',path]
        for key in ('I','lim0','lim1','lpb0','lpb1','mfb0','mfb1','lambda0','lambda1',
                    'ncurves0','ncurves1'):
            cmd.extend(('-'+key,cfg[key]))
        cmd.extend(('-nq',nq) if nq else ('-q1',q+self.step))
        remaining = BUDGET-self.costs[arm] if phase=='ordinary' else None
        timer = execute(cmd,remaining)
        if not path.exists():
            assert timer['partial']
            partials = list(path.parent.glob(path.name+'.tmp.*'))
            if partials:
                assert len(partials)==1
                partials[0].replace(path)
            else:
                path.touch()
        job = dict(arm=arm,poly=label,q=q,nq=nq,phase=phase,path=path.name,**timer)
        self.jobs.append(job)
        if phase!='withheld':
            self.costs[arm] += job['cpu']
        self.emit('sieve',**job)
        return job

    def pilot(self):
        for label in LABELS:
            self.makefb('pilot',label)
        jobs = {label:[] for label in LABELS}
        for k,q in enumerate((self.qmin*11//12,self.qmin*35//36)):
            for label in LABELS[k:]+LABELS[:k]:
                jobs[label].append(self.sieve('pilot',label,q,'selection',24))
        before = process_time()
        for label,group in jobs.items():
            rows = self.rows(label)
            paths = [self.dest/j['path'] for j in group]
            rows.ingest(paths)
            for path in paths:
                check_window(path,24,self.qmin)
            native = sum(j['native_cpu'] for j in group)
            self.pilot_scores[label] = dict(**rows.stats(),native_cpu=native,
                                             usable_per_cpu=rows.usable/native,
                                             unique_per_cpu=len(rows.seen)/native)
        scores = self.pilot_scores
        self.picked = max(LABELS,key=lambda k:(scores[k]['usable_per_cpu'],scores[k]['unique_per_cpu']))
        self.costs['pilot'] += process_time()-before
        self.emit('locked',choice=self.picked,scores=scores,charged_cpu=self.costs['pilot'])

    def collect(self):
        arms = ('default','pilot') if self.index%2 else ('pilot','default')
        for arm in arms:
            tick = used_cpu()
            if arm=='pilot':
                self.pilot()
            else:
                self.makefb('default','A')
            self.costs[arm] = used_cpu()-tick
        self.pilot_cost = dict(self.costs)
        round_number = 0
        done = set()
        while len(done)<2:
            q=self.qmin+round_number*self.step
            for arm in (arms if round_number%2==0 else tuple(reversed(arms))):
                if arm in done:
                    continue
                label = self.picked if arm=='pilot' else 'A'
                accumulated, tick = self.costs[arm], used_cpu()
                j=self.sieve(arm,label,q,'ordinary')
                self.costs[arm] = accumulated+(used_cpu()-tick)
                if j['partial'] or self.costs[arm]>=BUDGET:
                    done.add(arm)
            round_number+=1
        assert all(abs(c-BUDGET)<0.15 for c in self.costs.values()), self.costs
        self.emit('cutoff',cpu=self.costs)
        for i,m in enumerate((5,6,7,8)):
            start = self.qmin*m//3
            order = (i+self.index-1)%3
            for label in LABELS[order:]+LABELS[:order]:
                self.sieve('diagnostic',label,start,'withheld',128)
        self.ledger.close()


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('cado_lib',type=Path)
    cli.add_argument('work',type=Path)
    cli.add_argument('case')
    cli.add_argument('--core',type=int,required=True)
    args=cli.parse_args()
    os.sched_setaffinity(0,{args.core})
    inputs=Path(__file__).resolve().parent.parent/'raw/smoothenum/one_shot_pilot_inputs.json'
    entry=next(e for e in json.loads(inputs.read_text()) if e['case']==args.case)
    run=Trial(args.cado_lib.resolve(),args.work.resolve()/args.case,entry['digits'],int(args.case.split('-')[1]))
    assert run.pool['A']['obj'].n==int(entry['modulus'])
    setup_log=(run.case/'poly.log').read_text()
    setup=re.findall(r'Total cpu/elapsed time .*?:\s*([\d.]+)/([\d.]+)',setup_log)[-1]
    info=dict(**entry,core=args.core,cfg=run.cfg,degree=len(run.pool['A']['obj'].get_polynomial(1))-1,
              shared_search_cpu=float(setup[0]),shared_search_wall=float(setup[1]),
              candidates={label:dict(polynomial=v['path'].read_text(),file=v['path'].name,score=v['obj'].MurphyF,
                                     sha256=hashlib.sha256(v['path'].read_bytes()).hexdigest())
                          for label,v in run.pool.items()})
    write_json(run.dest/'setup.json',info)
    run.collect()
    write_json(run.dest/'costs.json',dict(choice=run.picked,initial_cpu=run.pilot_cost,
                                          final_cpu=run.costs,selector=run.pilot_scores))
