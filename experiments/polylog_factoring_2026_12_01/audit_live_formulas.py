"""Verify the recorded decisions, modular identities, held-out certificates and paired results."""
from collections import Counter
from copy import deepcopy
import gzip
from hashlib import sha256
from itertools import islice
import json
from pathlib import Path

from live_formula_controller import CPU_NS, HERE, STEPS, checkpoint, execute, targeted_cf, verify

RAW = HERE.parent/'raw'/'smoothenum'


def records(name):
    with gzip.open(RAW/f'live_formula_{name}.jsonl.gz','rt') as src:
        return [json.loads(line) for line in src]


def main():
    plan=json.loads((HERE/'live-formula-plan.json').read_text())
    decisions=list(map(json.loads,(RAW/'live_formula_decisions.jsonl').read_text().splitlines()))
    assert [d['rules'] for d in decisions]==plan and len(plan)==len(STEPS)
    dev=records('development')
    starts=[]
    for r in dev:
        status,cursor,state=checkpoint(r['n'])
        assert (status,cursor)==(r['status'],r['cursor'])
        if status=='stalled':
            starts.append((r,state))
        elif status=='prefix-split':
            verify(r['n'],r['proof'])
    for i in range(len(plan)+1):
        ui=[]
        for r,state in starts:
            x=execute(deepcopy(state),r['cursor'],plan[:i],'dynamic','cap')
            ui.append((r['n'],x['state'],x['proof']))
            if i==len(plan):
                for key in ('state','proof','trace','probes'):
                    assert x[key]==r['pilot'][key]
        if i<len(plan):
            assert sha256(json.dumps(ui,sort_keys=True).encode()).hexdigest()==decisions[i]['prior_sha256']
    for n in (101*113,1009*1013,10007*10009):
        for q in (3,5,7,11,13,17,19,23,29,31):
            for root in range(1,q):
                if (root*root-n)%q==0:
                    for x,v in islice(targeted_cf(n,q,root),100):
                        assert v and v%q==0 and (x*x-v)%n==0

    moduli={r['n'] for r in dev}
    for dataset,expected in [('holdout',224),('late',192)]:
        rows=records(dataset)
        nums={r['n'] for r in rows}
        assert len(nums)==len(rows)==expected and moduli.isdisjoint(nums)
        moduli.update(nums)
        for r in rows:
            verify(r['n'],r.get('proof'))
            for key,v in r.get('runs',{}).items():
                verify(r['n'],v['proof'])
                if key.endswith('/cap'):
                    assert v['probes']<=sum(STEPS)
                elif v['proof']:
                    assert v['cpu_ns']<=CPU_NS
        stalled=[r for r in rows if r['status']=='stalled']
        print(dataset,'stalls',len(stalled))
        print({k:sum(r['runs'][k]['proof'] is not None for r in stalled) for k in sorted(stalled[0]['runs'])})
        if dataset=='holdout':
            print('target leave-out changed split',sum(bool(s['proof']) and 'target' in s['without'] and
                  not s['without']['target']['split'] for r in stalled if (s:=r['runs']['dynamic/cap'])))
        else:
            print('last-quarter hindsight',sum(any(v['proof'] for k,v in r['runs'].items() if k.endswith('/cap'))
                                               for r in stalled))
    with gzip.open(RAW/'live_formula_async.json.gz','rt') as src:
        async_studies=json.load(src)
    for tag,arms in async_studies.items():
        ids={c['n'] for c in arms['live']['cases']}
        assert moduli.isdisjoint(ids)
        moduli.update(ids)
        for arm,r in arms.items():
            assert ids=={c['n'] for c in r['cases']}
            assert len(r['proofs'])==r['solved'] and all(c['done'] for c in r['cases'])
            assert sum(sum(x.values()) for x in r['usage'].values())==r['probes']
            for n,proof in r['proofs'].items():
                verify(int(n),proof)
                assert r['case_cpu_ns'][n]<=r['budget_ns']
            for index,h in enumerate(r['history'],1):
                assert h['revision']==index and h['snapshot']['probes']<=h['probes']<=r['probes']
                assert h['snapshot']['revision']==index-1 and h['snapshot']['wall_s']<=h['wall_s']<=r['wall_s']
            print(tag,arm,r['solved'],'of',len(ids),'wall',round(r['wall_s'],2),'cpu',round(r['worker_cpu_s'],2))


if __name__=='__main__':
    main()
