"""Spend three quarters of each budget on the strongest incumbent before choosing again."""
from copy import deepcopy
import json
import os
import random
import sys
from time import thread_time_ns

from live_formula_controller import CPU_NS, Run, checkpoint, cohort, verify

TAG = 'strong-incumbent-late-switch-v1'
ARMS = ('best','next','target','cf2','feedback')


def execute(state,cursor,arm,mode):
    start = thread_time_ns()
    end = start+CPU_NS if mode=='cpu' else None
    run = Run(state,cursor)
    early_end = start+3*CPU_NS//4 if end else None
    run.batch('best',2304 if end is None else 10**8,early_end)
    run.expired = False
    before = run.total
    choice = None
    if not run.proof:
        choice = arm
        if arm=='feedback':
            s = run.snapshot()
            if s['deps']>=2:
                choice='next'
            elif s['open']>=60 and s['deps']==0:
                choice='target'
            else:
                choice='best'
        run.batch(choice,768 if end is None else 10**8,end)
    time_used = thread_time_ns()-start
    return dict(proof=run.proof if not end or time_used<=CPU_NS else None,action=choice,
                initial_probes=before,probes=run.total,cpu_ns=time_used)


if __name__=='__main__':
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    with open(sys.argv[1],'w') as out:
        for bits,group,index,n in cohort(TAG,32,(56,64,72)):
            status,cursor,state=checkpoint(n)
            r=dict(bits=bits,n=n,index=index,group=group,status=status)
            if status=='stalled':
                jobs=[(arm,mode) for arm in ARMS for mode in ('cap','cpu')]
                random.Random(f'late/{n}').shuffle(jobs)
                r['runs']={arm+'/'+mode:execute(deepcopy(state),cursor,arm,mode) for arm,mode in jobs}
            elif status=='prefix-split':
                verify(n,state)
                r['proof']=state
            print(json.dumps(r,separators=(',',':')),file=out)
