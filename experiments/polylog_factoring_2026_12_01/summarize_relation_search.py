"""Export paired comparisons, sealed policies, observed features and checksums."""
import argparse
from collections import Counter
import hashlib
from pathlib import Path
from run_relation_search import ARMS,headers,read,write

COUNTS=('primary','fully_smooth','direct_old','new_combinations','all_increment','unique_new')


def build(work):
    cases={}
    totals={k:{a:Counter() for a in ARMS} for k in ('timed','equal_collection')}
    paired={k:[] for k in totals}
    for i in range(1,5):
        name=f'c100-{i}'; folder=work/name
        with (folder/'seed.rels').open('rb') as f: seed_digest=hashlib.file_digest(f,'sha256').hexdigest()
        cases[name]=dict(seed_sha256=seed_digest,rounds=[])
        for epoch in (1,2):
            d=folder/f'r{epoch}'
            row=dict(snapshot=read(d/'snapshot.json'),prep=read(d/'prep.json'),choice=read(d/'model.policy.json'))
            for key,location in (('timed',d),('equal_collection',d/'equal')):
                result={a:read(location/(a+'.audit.json')) for a in ARMS}
                assert len({v['seed_primary'] for v in result.values()})==1
                assert len({v['seed_unique'] for v in result.values()})==1
                for a,v in result.items():
                    assert v['purge']['unique']==v['seed_unique']+v['unique_new']
                    assert v['primary']==v['fully_smooth']+v['direct_old']+v['new_combinations']
                    assert v['all_increment']>=v['primary']
                    tab=totals[key][a]
                    tab.update({k:v[k] for k in COUNTS})
                    tab['native_cpu']+=sum(t['native_cpu'] for t in v['timing']['operations'])
                paired[key].append([result[a]['primary'] for a in ARMS])
                for a,report in result.items():
                    todo=location/(a+'.todo')
                    if todo.is_file():
                        report['todo_sha256']=hashlib.sha256(todo.read_bytes()).hexdigest()
                        attempted=sorted(headers(list(location.glob(a+'-target.rels'))))
                        content=''.join(f'{s} {q} {r}\n' for s,q,r in attempted).encode()
                        report['distinct_target_ideals']=len(attempted)
                        report['attempted_targets_sha256']=hashlib.sha256(content).hexdigest()
                row[key]=result
            if epoch==2:
                extra=d/'corrected'
                decision=read(extra/'model.policy.json')
                correction=dict(choice=decision,feedback=read(work/'r2.corrected-advisor.json')[name])
                if decision['schedule_changed']:
                    correction['timed']=read(extra/'model.audit.json')
                    correction['equal_collection']=read(extra/'equal/model.audit.json')
                row['corrected_feedback']=correction
            cases[name]['rounds'].append(row)
    return dict(arms=ARMS,cases=cases,totals=totals,paired_counts=paired)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('work',type=Path)
    ap.add_argument('output',type=Path)
    opts=ap.parse_args()
    write(opts.output,build(opts.work))
