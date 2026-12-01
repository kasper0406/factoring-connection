"""Two blinded, equal-wall-budget rounds of native relation-directed sieving."""
import argparse
from collections import Counter
import hashlib
import json
from math import log
import os
from pathlib import Path
import re
import resource
import subprocess
from time import monotonic
from relation_targets import LIMITS, State, catalog, polys_for

ARMS=('model','graph','ordinary')
BUDGET=75.
HEADER=re.compile(rb'# Now sieving side-(\d+) q=(\d+)(?:=[^;]+)?; rho=(\d+)')
BASELINE=dict(buckets=[dict(kind='ground',side='*',weight=1,powers={'q':-1})])


def read(path):
    return json.loads(path.read_text())


def write(path,data):
    tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(data,indent=2)+'\n')
    tmp.replace(path)


def jobs(folder,epoch,arm,equal=False):
    d=folder/f'r{epoch}'
    if equal: d=d/'equal'
    return sorted(d.glob(arm+'-*.rels'))


def prior_paths(folder,epoch):
    return [folder/'seed.rels']+[path for k in range(1,epoch) for equal in (False,True) for a in ARMS for path in jobs(folder,k,a,equal)]


def headers(paths):
    out=set()
    for p in paths:
        with p.open('rb') as f:
            for line in f:
                if line.endswith(b'\n') and line.startswith(b'# Now sieving'):
                    m=HEADER.match(line)
                    assert m,line
                    out.add(tuple(map(int,m.groups())))
    return out


def features(action):
    k=action
    return dict(q=k['q']/LIMITS[k['side']]**len(k['nodes']), shape=k['shape'],
                degree=k['degree']+1,touch=k['touch']+1,size=k['size']+1,depth=k['depth']+1)


def plan_actions(actions,policy):
    # One bucket is a ranking the advisor defines over real congruence targets.
    picks=[]; seen=set()
    def emit(i):
        if i not in seen:
            picks.append(i); seen.add(i)
    for i in policy.get('first',[]):
        assert 0<=i<len(actions)
        emit(i)
    queues=[]
    for rule in policy['buckets']:
        kind,side,powers=rule['kind'],rule['side'],rule['powers']
        assert kind in ('ground','open','chord','*') and side in (0,1,'*')
        assert powers.keys() <= {'q','shape','degree','touch','size','depth'}
        assert all(abs(v)<=20 for v in powers.values()) and 1<=rule['weight']<=20
        def rank(i):
            a=actions[i]; f=features(a)
            return (-sum(power*log(f[k]) for k,power in powers.items()),-a['degree'],a['side'],a['q'],a['r'])
        ids=[i for i,a in enumerate(actions) if kind in ('*',a['kind']) and side in ('*',a['side'])]
        queues.append((iter(sorted(ids,key=rank)),rule['weight']))
    while queues and len(picks)<5000:
        active=[]
        for stream,weight in queues:
            for _ in range(weight):
                i=next(stream,None)
                while i in seen: i=next(stream,None)
                if i is None: break
                emit(i)
            else: active.append((stream,weight))
        queues=active
    return picks[:5000]


def prep(lib,old,folder,epoch):
    t=monotonic()
    dest=folder/f'r{epoch}'; dest.mkdir()
    pp,bad,skew=polys_for(lib,old/'candidates/A.poly')
    paths=prior_paths(folder,epoch)
    state=State(bad,paths)
    used=headers(paths[1:]) if epoch>1 else set()
    actions=catalog(state,pp[0],skew,used)
    with (dest/'catalog.jsonl').open('w') as f:
        for a in actions: f.write(json.dumps(a,separators=(',',':'))+'\n')
    # Stratified examples and the entire catalog are public to both selectors.
    samples=[]; counts={}
    for kind in ('ground','open','chord'):
        for side in (0,1):
            ids=[i for i,v in enumerate(actions) if v['kind']==kind and v['side']==side]
            counts[kind+str(side)]=len(ids)
            if not ids: continue
            order=sorted(ids,key=lambda i:actions[i]['q'])
            i=order[0]
            samples.append(dict(id=i,**actions[i]))
    last=510000
    if epoch>1:
        oldq=headers([p for equal in (False,True) for a in ARMS for p in jobs(folder,epoch-1,a,equal) if '-ordinary' in p.name or '-fallback' in p.name])
        last=max([last]+[q+1 for side,q,r in oldq])
    snap=dict(case=folder.name,round=epoch,unique=len(state.seen),usable=state.usable,
              ordinary_q0=last,counts=counts,samples=samples,skew=skew,
              catalog_sha256=hashlib.sha256((dest/'catalog.jsonl').read_bytes()).hexdigest())
    if epoch>1:
        prev=read(folder/'r1/equal/model.audit.json')
        snap['own_timed_first_round']=read(folder/'r1/model.audit.json')['primary']
        snap['own_last']={k:prev[k] for k in ('unique_new','primary','fully_smooth','direct_old','new_combinations','all_increment','attempt_classes')}
        snap['own_last']['full_policy']=read(folder/'r1/model.policy.json')['policy']
    write(dest/'snapshot.json',snap)
    write(dest/'prep.json',dict(wall=monotonic()-t))


def native_run(lib,old,out,extra,deadline):
    cmd=[lib/'sieve/las','-poly',old/'candidates/A.poly','-fb1',old/'trial/default-A.fb','-t',1,'-I',11,
         '-lim0',650000,'-lim1',800000,'-lpb0',25,'-lpb1',26,'-mfb0',48,'-mfb1',51,
         '-lambda0',1.90,'-lambda1',1.93,'-ncurves0',9,'-ncurves1',11,'-out',out,*extra]
    def cpu():
        u=resource.getrusage(resource.RUSAGE_CHILDREN)
        return u.ru_utime+u.ru_stime
    tick,cput=monotonic(),cpu()
    p=subprocess.Popen(list(map(str,cmd)),stdout=subprocess.DEVNULL,stderr=subprocess.PIPE)
    partial=False
    try: _,err=p.communicate(timeout=None if deadline is None else max(0,deadline-monotonic()))
    except subprocess.TimeoutExpired:
        p.kill(); _,err=p.communicate(); partial=True
    if p.returncode and not partial: raise RuntimeError(err.decode()[-2500:])
    if not out.exists():
        assert partial
        parts=list(out.parent.glob(out.name+'.tmp.*'))
        if parts:
            assert len(parts)==1
            parts[0].replace(out)
        else: out.touch()
    return dict(wall=monotonic()-tick,native_cpu=cpu()-cput,partial=partial)


def run(lib,old,folder,epoch,index,equal=False,recheck=False):
    d=folder/f'r{epoch}'
    snap=read(d/'snapshot.json')
    working=d/'corrected' if recheck else d
    out=working/'equal' if equal else working
    out.mkdir(exist_ok=True)
    order=(index-1+epoch-1+int(equal))%3
    for arm in (('model',) if recheck else ARMS[order:]+ARMS[:order]):
        assert not (out/(arm+'.time.json')).exists()
        previous=read(d/'prep.json')['wall'] if arm!='ordinary' and not equal else 0.
        decision=read(working/'model.policy.json') if arm=='model' else {}
        latency=0. if equal else decision.get('latency',0.)
        start=monotonic()
        deadline=start+BUDGET-previous-latency
        times=[]; n=0
        if arm!='ordinary' and monotonic()<deadline:
            actions=[json.loads(x) for x in (d/'catalog.jsonl').read_text().splitlines()]
            policy=decision.get('policy',BASELINE)
            ids=plan_actions(actions,policy)
            todo=out/(arm+'.todo')
            with todo.open('w') as f:
                for i in ids:
                    a=actions[i]
                    f.write(f"{a['side']} {a['q']} {a['r']}\n")
            n=len(ids)
            if equal: deadline=monotonic()+BUDGET
            if n and monotonic()<deadline:
                times.append(native_run(lib,old,out/(arm+'-target.rels'),['-allow-compsq','-allow-largesq','-todo',todo],deadline))
        if monotonic()<deadline:
            q=snap['ordinary_q0']
            phase='ordinary' if arm=='ordinary' else 'fallback'
            times.append(native_run(lib,old,out/(arm+'-'+phase+'.rels'),['-sqside',1,'-q0',q,'-q1',q+500000],deadline))
        write(out/(arm+'.time.json'),dict(arm=arm,prep=previous,latency=latency,planned=n,
              operations=times,charged=previous+latency+monotonic()-start))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('mode',choices=('seed','prep','run','equal','corrected','corrected-equal'));ap.add_argument('lib',type=Path)
    ap.add_argument('previous',type=Path);ap.add_argument('case_dir',type=Path)
    ap.add_argument('epoch',type=int);ap.add_argument('core',type=int)
    a=ap.parse_args(); os.sched_setaffinity(0,{a.core})
    if a.mode=='seed':
        a.case_dir.mkdir(parents=True,exist_ok=True)
        out=a.case_dir/'seed.rels'
        assert not out.exists()
        native_run(a.lib,a.previous,out,['-sqside',1,'-q0',500000,'-q1',510000],None)
    elif a.mode=='prep': prep(a.lib,a.previous,a.case_dir,a.epoch)
    else: run(a.lib,a.previous,a.case_dir,a.epoch,int(a.case_dir.name.rsplit('-',1)[1]),a.mode in ('equal','corrected-equal'),a.mode.startswith('corrected'))
