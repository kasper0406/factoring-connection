"""Continue computing while an external advisor replaces a JSON rule on batch boundaries."""
import argparse
from collections import Counter, defaultdict
import json
from math import isqrt
from pathlib import Path
import re
from time import monotonic, thread_time_ns

from live_formula_controller import Run, checkpoint, choose, cohort
from replay_stalled_blocks import Relations, advance

TAG = 'live-formula-nonblocking-v1'
BUDGET = 3_000_000_000


def publish(path,data):
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data))
    tmp.replace(path)


def post_rules(work,rules,reason):
    if (work/'live.json').exists():
        raise ValueError('The worker has finished.')
    dashboard = json.loads((work/'dashboard.json').read_text())
    prior = work/'plan.json'
    if prior.exists() and json.loads(prior.read_text())['revision'] > dashboard['revision']:
        raise ValueError('The preceding rules are still pending.')
    if not rules or rules[-1].get('when') or not reason:
        raise ValueError('Supply a reason and a final default action.')
    for entry in rules:
        action=entry['use']
        if action not in ('ordinary','size','best','next','target'):
            if not re.fullmatch(r'cf[1-9][0-9]*',action):
                raise ValueError(f'Unknown generator {action}')
            if any(isqrt(x['n']*int(action[2:]))**2==x['n']*int(action[2:]) for x in dashboard['cases']):
                raise ValueError('The continued fraction requires a nonsquare radicand.')
        choose([entry,{'use':'ordinary'}],dashboard['cases'][0])
    publish(prior,dict(revision=dashboard['revision']+1,rules=rules,reason=reason,snapshot=dashboard))


def cases(replication):
    if replication:
        for bits,group,index,n in cohort('live-formula-warm-v2',6,(88,96,104)):
            state=Relations(n)
            cursor,proof=advance(state,1,0,384)
            assert not proof
            yield Run(state,cursor)
        return
    counts = Counter()
    for bits,group,index,n in cohort(TAG,160,(80,88,96)):
        if counts[bits,group]>=4:
            continue
        status,cursor,state = checkpoint(n)
        if status=='stalled':
            counts[bits,group]+=1
            yield Run(state,cursor)
    assert len(counts)==6 and min(counts.values())==4


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path)
    p.add_argument('arm',choices=['live','best','ordinary','first-rule','publish'])
    p.add_argument('--replication',action='store_true')
    p.add_argument('--rules',type=json.loads)
    p.add_argument('--reason')
    args=p.parse_args()
    work=args.work
    if args.arm=='publish':
        post_rules(work,args.rules,args.reason)
        return
    work.mkdir(parents=True,exist_ok=True)
    if args.arm=='live' and any((work/f).exists() for f in ('plan.json','dashboard.json','live.json')):
        raise ValueError('Choose a fresh live-run directory.')
    runs=list(cases(args.replication))
    budget=4_000_000_000 if args.replication else BUDGET
    spent=Counter(); done=set(); credited={}; history=[]; last_read=-1
    last_report=0.; revision=0
    rules=[{'use': 'ordinary' if args.arm=='live' else args.arm}]
    if args.arm=='first-rule':
        rules=[{'when':{'open_min':10},'use':'target'},{'use':'best'}]
    start=monotonic(); cpu0=thread_time_ns()
    usage=defaultdict(Counter)
    def report():
        states=[]
        for r in runs:
            states.append(dict(n=r.n,done=r.n in done,probes=r.total,**r.snapshot()))
        return dict(wall_s=monotonic()-start,worker_cpu_s=(thread_time_ns()-cpu0)/1e9,
                    revision=revision,solved=len(credited),cases=states,
                    probes=sum(r.total for r in runs))
    while len(done)<len(runs):
        for r in runs:
            if r.n in done:
                continue
            tick=thread_time_ns()
            if args.arm=='live' and monotonic()-last_read>0.08:
                planfile=work/'plan.json'
                if planfile.exists():
                    plan=json.loads(planfile.read_text())
                    if plan['revision']>revision:
                        revision=plan['revision'];rules=plan['rules']
                        history.append(dict(revision=revision,wall_s=monotonic()-start,
                                            probes=sum(x.total for x in runs),rules=rules,
                                            snapshot=plan['snapshot'],reason=plan['reason']))
                last_read=monotonic()
            action=choose(rules,r.snapshot()) if args.arm in ('live','first-rule') else args.arm
            r.batch(action,256,tick+budget-spent[r.n])
            elapsed=thread_time_ns()-tick
            spent[r.n]+=elapsed
            usage[revision][action]+=r.trace[-1]['probes']
            if r.proof or spent[r.n]>=budget:
                done.add(r.n)
                if r.proof and spent[r.n]<=budget:
                    credited[r.n]=r.proof
            if args.arm=='live' and monotonic()-last_report>=0.35:
                publish(work/'dashboard.json',report())
                last_report=monotonic()
    result=report()
    result.update(tag='live-formula-warm-v2' if args.replication else TAG,arm=args.arm,budget_ns=budget,history=history,usage=usage,
                  proofs=credited,case_cpu_ns=spent)
    publish(work/(args.arm+'.json'),result)


if __name__=='__main__':
    main()
