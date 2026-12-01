"""Two live CADO workers with a separate snapshot reader and nonblocking advice queue."""
import argparse
from multiprocessing import Process
import os
from pathlib import Path
from time import monotonic, sleep

from audit_relation_search import full
from relation_targets import LIMITS, State, catalog, polys_for
from run_relation_search import headers, native_run, plan_actions, read, write


def completed(work):
    return sorted((read(p) for p in work.glob('batch-*.json')),key=lambda j:j['stop'])


MAX_SECONDS = 900


def worker(lib, old, work, start, lane, q_start):
    os.sched_setaffinity(0,{lane})
    count=0
    ordinary=0
    finished=0
    while monotonic()<start:
        sleep(.01)
    while monotonic()<start+MAX_SECONDS and not (work/'stop').exists():
        proposal=work/f'p{finished+1}.ready.json'
        tasks=[]
        if lane==1 and proposal.exists():
            finished+=1
            tasks=[(group['name'],['-allow-compsq','-allow-largesq','-todo',group['todo']],finished)
                   for group in read(proposal)]
        if not tasks:
            q=q_start+2000*(2*ordinary+lane)
            ordinary+=1
            tasks=[('ordinary',['-sqside',1,'-q0',q,'-q1',q+2000],0)]
        for kind,flags,phase in tasks:
            path=work/f'batch-{lane}-{count:03}.rels'
            begin=monotonic()-start
            timer=native_run(lib,old,path,flags,start+MAX_SECONDS)
            write(path.with_suffix('.json'),dict(lane=lane,kind=kind,phase=phase,file=path.name,
                                                start=begin,stop=monotonic()-start,**timer))
            count+=1
        if lane==1 and finished==2:
            (work/'stop').touch()
    (work/f'lane-{lane}.done').touch()


def wait_until(test,workers,start):
    while not test():
        if monotonic()-start>MAX_SECONDS or any(p.exitcode is not None and p.exitcode!=0 for p in workers):
            raise RuntimeError('worker failed or the demonstration time limit expired')
        sleep(.1)


def snapshot(lib,old,seed,work,phase,start):
    batch=completed(work)
    paths=[work/j['file'] for j in batch]
    polys,bad,skew=polys_for(lib,old/'candidates/A.poly')
    state=State(bad,[seed,*paths])
    taken=headers([work/j['file'] for j in batch if j['phase']])
    actions=catalog(state,polys[0],skew,taken)
    examples={}
    for kind in ('ground','open','chord'):
        for side in (0,1):
            options=[(a['q'],i,a) for i,a in enumerate(actions) if a['kind']==kind and a['side']==side]
            if options:
                _,i,a=min(options)
                examples[kind+str(side)]=dict(id=i,q=a['q'],r=a['r'],point=a['point'],available=len(options))
    data=dict(phase=phase,seconds=monotonic()-start,unique=len(state.seen),primary=state.usable,
              batches=batch,examples=examples)
    if phase==2:
        # Count each previous directed batch against the same ordinary-only background.
        background=[seed]+[work/j['file'] for j in batch if j['kind']=='ordinary']
        base=full(background,bad)[0]
        data['previous_tests']=[dict(kind=j['kind'],native_cpu=j['native_cpu'],
                                     added=full(background+[work/j['file']],bad)[0]-base)
                                for j in batch if j['phase']==1]
    write(work/f'p{phase}.snapshot.json',data)
    return actions


def run(lib,old,seed,work,q_start):
    work.mkdir(parents=True,exist_ok=False)
    os.sched_setaffinity(0,{2})
    start=monotonic()+1
    workers=[Process(target=worker,args=(lib,old,work,start,lane,q_start)) for lane in (0,1)]
    for p in workers:p.start()
    try:
        for phase in (1,2):
            wait_until(lambda: any(j['lane']==0 for j in completed(work)) if phase==1
                       else any(j['phase']==1 for j in completed(work)),workers,start)
            actions=snapshot(lib,old,seed,work,phase,start)
            released=monotonic()-start
            path=work/f'p{phase}.advice.json'
            wait_until(path.is_file,workers,start)
            received=monotonic()-start
            decision=read(path)
            groups=[]
            used=set()
            for group in decision['groups']:
                ids=plan_actions(actions,dict(buckets=[group['rule']]))
                selected=[i for i in ids if i not in used][:group['count']]
                assert selected
                used.update(selected)
                todo=work/f'p{phase}-{len(groups)}.todo'
                todo.write_text(''.join(f"{actions[i]['side']} {actions[i]['q']} {actions[i]['r']}\n" for i in selected))
                groups.append(dict(name=group['name'],todo=str(todo),count=len(selected)))
            write(work/f'p{phase}.timing.json',dict(released=released,received=received,queued=monotonic()-start))
            write(work/f'p{phase}.ready.json',groups)
        wait_until(lambda:(work/'stop').exists(),workers,start)
    finally:
        (work/'stop').touch()
        for p in workers:p.join()
    assert all(p.exitcode==0 for p in workers)
    write(work/'batches.json',completed(work))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    for arg in ('lib','old','seed','work'):ap.add_argument(arg,type=Path)
    ap.add_argument('--q-start',type=int,default=600000)
    a=ap.parse_args();run(a.lib,a.old,a.seed,a.work,a.q_start)
