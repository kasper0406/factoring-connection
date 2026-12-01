"""Blind checkpoint decisions and paired resource tests for signed congruences of squares."""
import argparse
from collections import Counter, defaultdict
from copy import deepcopy
from hashlib import sha256
import json
from math import isqrt, log
import os
from pathlib import Path
import random
import sys
from time import thread_time_ns, monotonic_ns

from flint import fmpz
from gmpy2 import jacobi

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'polylog_factoring_2026_11_30'))
from replay_parallel_formulas import ALTERNATIVES
from replay_stalled_blocks import BASE, Relations, WIDTH, block, checkpoint, cohort, ease_score, repair_score
from summarize_stalled_blocks import agent_choice, verify
from check_equation_pair_rules import convergents

SIZES = (36,40,44,48,56,64,72)
STEPS = (128,256,384,768,768,768)
DEV = 'live-equation-discovery-v1'
HOLD = 'live-equation-holdout-v1'
CPU_NS = 12_000_000
HERE = Path(__file__).resolve().parent


def targeted_cf(n, q, root):
    # Convergents u/v of (sqrt(n)-root)/q give x=q*u+root*v.
    # x^2-n*v^2 alternates between signed q*D, where D is the next complete denominator.
    p, den = -root, q
    older, newer = root,q
    floor_root = isqrt(n)
    sign = -1
    while True:
        a = (floor_root+p)//den
        x = (a*newer+older)%n
        p = a*den-p
        den = (n-p*p)//den
        yield x,sign*q*den
        older,newer = newer,x
        sign = -sign


class Run:
    def __init__(self,state,cursor):
        self.mat = state
        self.n = state.n
        self.bits = self.n.bit_length()
        self.cursor = cursor
        self.k = None
        self.alt_cursor = 0
        self.turn = 0
        self.cfs = {}
        self.ranking = []
        self.choice_index = 0
        self.chosen = None
        self.anchor = None
        self.anchored = {}
        self.origins = ['prefix']*len(state.rows)
        self.seen = {self.key(x,v) for x,v in state.rows}
        self.trace = []
        self.last = dict(action='prefix', usable=0, deps=0, new=0)
        self.total = 0
        self.proof = None
        self.elapsed = 0
        self.expired = False

    def key(self,x,v):
        x %= self.n
        return min(x,self.n-x),v

    def snapshot(self):
        return dict(bits=self.bits, open=sum(count==1 for count in self.mat.large.values()),
                    rank=len(self.mat.pivots), deps=self.mat.dependencies, last=self.last['action'],
                    recent=self.last['usable'], recent_deps=self.last['deps'], new=self.last['new'])

    def ordinary(self):
        x = isqrt(self.n)+1+self.cursor
        self.cursor += 1
        return x, x*x-self.n, 'ordinary'

    def size(self):
        if self.bits > 40:
            return self.ordinary()
        if self.k is None:
            live = sorted(q for q,c in self.mat.large.items() if c==1)[:32]
            scores = {}
            for k in ALTERNATIVES:
                xs = block(self.n,k,0,WIDTH)
                scores[str(k)] = dict(ease=ease_score(self.n,k,xs), **repair_score(self.n,k,xs,live))
            self.k = int(agent_choice(scores))
        self.turn += 1
        if self.turn % 2:
            return self.ordinary()
        x = isqrt(self.k*self.n)+1+self.alt_cursor
        self.alt_cursor += 1
        return x,x*x-self.k*self.n,'multiplier'

    def get_cf(self,k):
        if k not in self.cfs:
            self.cfs[k] = convergents(self.n,k)
        x,v,_,_ = next(self.cfs[k])
        return x,v,f'cf{k}'

    def start_anchor(self):
        self.anchor = None
        for q in sorted(q for q,c in self.mat.large.items() if c==1 and q not in self.anchored):
            # The prefix's multiplier is 1, but later history can give a nonresidue.
            if pow(self.n%q,(q-1)//2,q)!=1:
                continue
            r = int(fmpz(self.n%q).sqrtmod(q))
            self.anchored[q] = targeted_cf(self.n,q,min(r,q-r))
            self.anchor = q
            break

    def generate(self,action,t):
        if action=='ordinary':
            return self.ordinary()
        if action=='size':
            return self.size()
        if action=='target':
            if t%16==0 or self.anchor is not None and self.mat.large[self.anchor]!=1:
                self.start_anchor()
            if self.anchor is None:
                return self.get_cf(1)
            x,v = next(self.anchored[self.anchor])
            return x,v,'target'
        if action in ('best','next'):
            if not self.ranking:
                def score(k):
                    target = k*self.n
                    two = (2 if target%8==1 else 1 if target%4==1 else 0.5)*log(2)
                    return two - log(k)/2 + sum((1+int(jacobi(target,p)))*log(p)/(p-1)
                                                for p in BASE[1:16])
                self.ranking = sorted((1,3,5,7,11,13,17,19,21,23,29,31),key=score,reverse=True)
            if action=='best':
                return self.get_cf(self.ranking[0])
            if t==0:
                self.choice_index = (self.choice_index+1)%len(self.ranking)
                self.chosen = self.ranking[self.choice_index]
            return self.get_cf(self.chosen)
        if action.startswith('cf'):
            return self.get_cf(int(action[2:]))
        raise ValueError(action)

    def batch(self,action,limit,end=None):
        m = self.mat
        old = len(m.rows),m.usable,m.dependencies
        used = 0
        for t in range(limit):
            if end is not None and thread_time_ns() >= end:
                self.expired = True
                break
            x,v,origin = self.generate(action,t)
            used += 1
            key = self.key(x,v)
            if key in self.seen:
                continue
            before = len(m.rows)
            proof = m.add(x,v)
            if len(m.rows)>before:
                self.seen.add(key)
                self.origins.append(origin)
            if proof:
                verify(self.n,proof)
                self.proof = proof
                break
        self.total += used
        self.last = dict(action=action,new=len(m.rows)-old[0],usable=m.usable-old[1],
                         deps=m.dependencies-old[2],probes=used)
        self.trace.append(self.last)


def choose(rules,state):
    for entry in rules:
        ok = True
        for key,value in entry.get('when',{}).items():
            if key.endswith('_min'):
                ok &= state[key[:-4]] >= value
            elif key.endswith('_max'):
                ok &= state[key[:-4]] <= value
            else:
                ok &= state[key] == value
        if ok:
            return entry['use']
    raise ValueError('missing default action')


def ablate(run):
    """Re-eliminate the same accepted rows, with one generating family omitted."""
    out = {}
    for omit in sorted(set(run.origins)-{'prefix'}):
        m = Relations(run.n)
        proof = None
        for origin,(x,v) in zip(run.origins,run.mat.rows,strict=True):
            if origin != omit:
                found = m.add(x,v)
                if found:
                    verify(run.n,found)
                    proof = found
        out[omit] = dict(deps=m.dependencies,split=proof is not None)
    return out


def execute(state,cursor,plan,arm,mode,analyze=False,blind=()):
    start = thread_time_ns()
    wall = monotonic_ns()
    run = Run(state,cursor)
    end = start+CPU_NS if mode=='cpu' else None
    for i,step in enumerate(STEPS[:len(plan)]):
        if arm == 'dynamic':
            action = choose(plan[i],run.snapshot())
        elif arm == 'blind':
            action = blind[i]
        else:
            action = arm
        run.batch(action,step,end)
        if run.proof or run.expired:
            break
    # In the time trial, continue the last policy after the candidate-budget checkpoints.
    while mode=='cpu' and not run.proof and not run.expired:
        if arm=='dynamic':
            action = choose(plan[-1],run.snapshot())
        run.batch(action,STEPS[-1],end)
    elapsed = thread_time_ns()-start
    wall_elapsed = monotonic_ns()-wall
    credited = run.proof if end is None or elapsed<=CPU_NS else None
    summary = dict(proof=credited, late=bool(run.proof and not credited),probes=run.total,
                   cpu_ns=elapsed,wall_ns=wall_elapsed,trace=run.trace,state=run.snapshot(),
                   by_origin=dict(Counter(run.origins)),n=run.n)
    if analyze:
        summary['without'] = ablate(run)
    return summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=['pilot','holdout'])
    p.add_argument('--plan',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--per-group',type=int)
    args = p.parse_args()
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    plan = json.loads(args.plan.read_text())
    pilot = args.mode=='pilot'
    blind = {} if pilot else json.loads((HERE/'live-formula-blind.json').read_text())
    if not pilot:
        assert len(plan)==len(STEPS)
    tag = DEV if pilot else HOLD
    cases = args.per_group or (8 if pilot else 16)
    dashboard = defaultdict(list)
    with args.output.open('w') as output:
        for bits,group,index,n in cohort(tag,cases,SIZES):
            status,cursor,state = checkpoint(n)
            record = dict(n=n,bits=bits,group=group,index=index,status=status,cursor=cursor)
            if status=='stalled':
                if pilot:
                    run = execute(state,cursor,plan,'dynamic','cap',True)
                    record['pilot'] = run
                    dashboard[bits].append(run)
                else:
                    arms = ['ordinary','size','cf1','target','dynamic','best','next','blind']
                    jobs = [(arm,mode) for arm in arms for mode in ('cap','cpu')]
                    random.Random(f'order/{n}').shuffle(jobs)
                    record['runs'] = {}
                    for arm,mode in jobs:
                        record['runs'][arm+'/'+mode] = execute(deepcopy(state),cursor,plan,arm,mode,
                                                             arm=='dynamic' and mode=='cap',
                                                             blind=blind[str(bits)])
            elif status=='prefix-split':
                verify(n,state)
                record['proof']=state
            print(json.dumps(record,separators=(',',':')),file=output)
    if pilot:
        print('plan hash',sha256(args.plan.read_bytes()).hexdigest())
        for bits,runs in sorted(dashboard.items()):
            alive = [r for r in runs if not r['proof']]
            recent = Counter(a['trace'][-1]['action'] for a in alive) if plan else {}
            print(bits,'stalls',len(runs),'alive',len(alive),'active',dict(recent),
                  'examples [open,rank,recent,delta deps]',[[r['state'][k] for k in ('open','rank','recent','recent_deps')]
                                                          for r in alive[:4]])


if __name__=='__main__':
    main()
