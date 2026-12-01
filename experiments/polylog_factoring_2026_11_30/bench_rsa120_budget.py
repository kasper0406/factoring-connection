"""Equal-wall-time, single-core native LAS jobs; use the companion study protocol."""

import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
from multiprocessing import Process
import os
from pathlib import Path
import resource
import shutil
import subprocess
import sys
from time import monotonic, process_time, sleep, time

from flint import fmpz_poly
from rsa120_rows import Rows, LIMITS

RSA120 = int('227010481295437363334259960947493668895875336466084780038173258247009162675'
             '779735389791151574049166747880487470296548479')
ARMS = ('stock', 'automatic', 'agent')
REGIONS = (12, 11, 13)
SWITCHES = (360, 900, 1380)
DURATION = 1800


def write_json(path, value):
    tmp = path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(value, indent=2)+'\n')
    tmp.replace(path)


def read_json(path):
    return json.loads(path.read_text())


def cpu():
    u = resource.getrusage(resource.RUSAGE_CHILDREN)
    return u.ru_utime+u.ru_stime


def prepare(lib, work):
    sys.path.insert(0, str(lib/'scripts'))
    from cadofactor.cadotask import Polynomials

    stock = Polynomials((work/'poly/c120.poly').read_text().splitlines())
    pool = []
    for path in (work/'poly').glob('c120.poly.*'):
        if path.suffix[1:].isdigit():
            p = Polynomials(path.read_text().splitlines())
            assert p.n == RSA120 and p.MurphyF > 0
            pool.append((p.MurphyF, path.name, path, p))
    selected = {}
    out = work/'candidates'
    out.mkdir(exist_ok=True)
    start, ticks = monotonic(), cpu()
    for i, (score, name, source, p) in enumerate(sorted(pool, key=lambda x: (-x[0], x[3] != stock, x[1]))[:3]):
        if i == 0:
            assert p == stock
        label = 'ABC'[i]
        path = out/(label+'.poly')
        shutil.copyfile(source, path)
        subprocess.run([lib/'sieve/makefb', '-poly', path, '-side', '1', '-lim', '3400000',
                        '-maxbits', '12', '-t', '1', '-out', out/(label+'.fb')],
                       capture_output=True, check=True)
        f, g = list(p.get_polynomial(1)), list(p.get_polynomial(0))
        bad = abs(int(fmpz_poly(f).discriminant()) * f[-1] * g[-1])
        selected[label] = dict(source=name, murphy=score, bad=bad, polynomial=path.read_text(),
                               sha256=sha256(path.read_bytes()).hexdigest())
    assert len(selected) == 3
    write_json(work/'candidates.json', dict(choices=selected, fb_cpu=cpu()-ticks,
                                           fb_wall=monotonic()-start))


class Trial:
    def __init__(self, lib, work, arm, start):
        self.lib, self.work, self.arm, self.start = lib, work, arm, start
        self.folder = work/arm
        self.folder.mkdir()
        self.choices = read_json(work/'candidates.json')['choices']
        self.poly = 'A'
        self.region = 12
        self.cursor = 600000
        self.rows = Rows(self.choices['A']['bad'])
        self.initial_files = []
        self.next_stage = 0
        self.pending = None
        self.files = []
        self.trend = []
        self.seq = 0
        self.cores = sorted(os.sched_getaffinity(0))[:3]
        assert len(self.cores) == 3
        self.occupied = 0.0
        self.cpu_start = process_time()+cpu()
        self.log = (self.folder/'log.jsonl').open('w', buffering=1)

    def elapsed(self):
        return monotonic()-self.start

    def emit(self, kind, **data):
        total_cpu = process_time()+cpu()-self.cpu_start
        self.log.write(json.dumps(dict(event=kind, elapsed=round(self.elapsed(), 3),
                                       total_cpu=total_cpu, **data))+'\n')

    def sieve(self, poly, region, q, *, nq=None):
        remain = DURATION-self.elapsed()
        if remain <= 0:
            return None
        core = self.cores[(ARMS.index(self.arm)+int(max(0,self.elapsed())//600))%len(self.cores)]
        os.sched_setaffinity(0, {core})
        self.seq += 1
        file = self.folder/f'job{self.seq:04}.rels'
        choices = self.work/'candidates'
        cmd = [self.lib/'sieve/las', '-poly', choices/(poly+'.poly'), '-fb1', choices/(poly+'.fb'),
               '-sqside', 1, '-I', region, '-lim0', LIMITS[0], '-lim1', LIMITS[1],
               '-lpb0', 27, '-lpb1', 28, '-mfb0', 52, '-mfb1', 54,
               '-lambda0', 1.92, '-lambda1', 1.93, '-ncurves0', 11, '-ncurves1', 14,
               '-t', 1, '-q0', q, '-out', file]
        cmd += ['-nq', nq] if nq is not None else ['-q1', q+2000]
        tick, before = monotonic(), cpu()
        proc = subprocess.Popen(list(map(str,cmd)), stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
        timed_out = False
        try:
            _, err = proc.communicate(timeout=max(0,self.start+DURATION-monotonic()))
        except subprocess.TimeoutExpired:
            proc.kill()
            _, err = proc.communicate()
            timed_out = True
        if proc.returncode and not timed_out:
            raise RuntimeError(err.decode()[-2000:])
        used = cpu()-before
        self.occupied += used
        if not file.exists():
            assert timed_out
            # LAS publishes by renaming a temporary file on clean exit.
            leftover = list(self.folder.glob(file.name+'.tmp.*'))
            if leftover:
                assert len(leftover) == 1
                leftover[0].replace(file)
            else:
                file.touch()
        job = dict(file=file.name, poly=poly, region=region, q=q, nq=nq, cpuid=core,
                   native_cpu=used, native_wall=monotonic()-tick, partial=timed_out,
                   start_s=tick-self.start, stop_s=monotonic()-self.start)
        self.files.append(job)
        self.emit('sieve', **job)
        return job

    def ingest(self, jobs):
        self.rows.ingest([self.folder/j['file'] for j in jobs])

    def apply(self, stage, selection):
        if stage == 'initial':
            assert selection in self.choices
            if selection != self.poly:
                self.poly, self.cursor = selection, 600000
                self.rows = Rows(self.choices[selection]['bad'])
                self.trend = []
            self.ingest([j for j in self.initial_files if j['poly'] == selection])
        else:
            assert selection in REGIONS
            self.region = selection
        self.emit('applied', stage=stage, selected=selection, stats=self.rows.stats())
        self.pending = None

    def diagnostic(self, stage):
        initial = stage == 'initial'
        options = list(self.choices) if initial else list(REGIONS)
        # Permute order across blocks to reduce systematic first-call effects.
        offsets = (630000, 680000) if initial else (self.cursor+15000, self.cursor+25000)
        jobs = {k: [] for k in options}
        for i, q in enumerate(offsets):
            for k in options[i:]+options[:i]:
                j = self.sieve(k if initial else self.poly, 12 if initial else k, q,
                               nq=24 if initial else 16)
                if j is None:
                    return
                jobs[k].append(j)
        scores = {}
        for k in options:
            poly = k if initial else self.poly
            tmp = Rows(self.choices[poly]['bad'])
            tmp.ingest([self.folder/j['file'] for j in jobs[k]], None if initial else self.rows)
            cost = sum(j['native_cpu'] for j in jobs[k])
            scores[k] = dict(**tmp.stats(), native_cpu=cost, usable_per_cpu=tmp.usable/cost,
                             unique_per_cpu=len(tmp.seen)/cost)
        state = dict(stage=stage, elapsed_at_observation=self.elapsed(), seconds_left=DURATION-self.elapsed(),
                     current_poly=self.poly, current_region=self.region, cursor=self.cursor,
                     stats=self.rows.stats(), recent=list(self.trend[-4:]), scores=scores,
                     murphy={k:x['murphy'] for k,x in self.choices.items()})
        self.emit('observation', **state)
        flat = [j for js in jobs.values() for j in js]
        if initial:
            self.initial_files = flat
        else:
            self.ingest(flat)
        if self.arm == 'automatic':
            best = max(options, key=lambda k:(scores[k]['usable_per_cpu'],scores[k]['unique_per_cpu']))
            self.apply(stage, best)
        else:
            write_json(self.folder/f'{stage}.json', state)
            self.pending = stage

    def run(self):
        sleep(max(0,self.start-monotonic()))
        self.cpu_start = process_time()+cpu()
        if self.arm != 'stock':
            self.diagnostic('initial')
        while self.elapsed() < DURATION:
            if self.pending is not None:
                reply = self.folder/f'{self.pending}.decision.json'
                if reply.exists():
                    self.apply(self.pending, read_json(reply)['selection'])
            if (self.arm != 'stock' and self.pending is None and self.next_stage < len(SWITCHES)
                    and self.elapsed() >= SWITCHES[self.next_stage]):
                stage = 'adapt'+str(self.next_stage+1)
                self.next_stage += 1
                self.diagnostic(stage)
                continue
            before = self.rows.stats()
            j = self.sieve(self.poly, self.region, self.cursor)
            if j is None:
                break
            self.cursor += 2000
            self.ingest([j])
            after = self.rows.stats()
            self.trend.append(dict(region=self.region, q=j['q'], native_cpu=j['native_cpu'],
                                   new_usable=after['usable']-before['usable'],
                                   new_unique=after['unique']-before['unique']))
            self.emit('progress', poly=self.poly, region=self.region, stats=after,
                      native_cpu=self.occupied)
        self.emit('end', poly=self.poly, region=self.region, stats=self.rows.stats(),
                  native_cpu=self.occupied, pending=self.pending)
        self.log.close()


def worker(lib, work, arm, start):
    Trial(lib, work, arm, start).run()


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('mode', choices=('prepare','run'))
    cli.add_argument('cado_lib', type=Path)
    cli.add_argument('work', type=Path)
    a = cli.parse_args()
    lib, work = a.cado_lib.resolve(), a.work.resolve()
    if a.mode == 'prepare':
        prepare(lib, work)
    else:
        assert not any((work/arm).exists() for arm in ARMS), 'use a fresh work directory'
        start = monotonic()+2
        write_json(work/'start.json', dict(start_utc=datetime.fromtimestamp(time()+2, timezone.utc).isoformat(),
                                           budget_seconds=DURATION, arms=ARMS))
        procs = [Process(target=worker, args=(lib,work,arm,start)) for arm in ARMS]
        for p in procs:
            p.start()
        for p in procs:
            p.join()
        assert all(p.exitcode == 0 for p in procs)
