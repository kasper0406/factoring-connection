"""Audit the live controller's worker occupancy and the deduplicated union of its rows."""
import argparse
from pathlib import Path
from audit_relation_search import full
from relation_targets import LIMITS, polys_for
from rsa120_rows import Rows
from run_relation_search import read, write


def audit(lib,old,seed,work):
    polys,bad,_=polys_for(lib,old/'candidates/A.poly')
    batches=read(work/'batches.json')
    main=[work/j['file'] for j in batches if j['lane']==0]
    fallback=[work/j['file'] for j in batches if j['lane']==1 and j['kind']=='ordinary']
    target=[work/j['file'] for j in batches if j['phase'] in (1,2)]
    valid=Rows(bad,limits=LIMITS)
    valid.ingest([seed,*main,*fallback,*target],polys=polys)
    seed_null=full([seed],bad)[0]
    counts={}
    for name,paths in [('main',main),('with_ordinary_fallback',main+fallback),
                       ('with_all_helper_output',main+fallback+target)]:
        graph,unrestricted,npoints,_=full([seed,*paths],bad)
        counts[name]=dict(primary=graph,all_rows=unrestricted,unique=npoints)
    last=counts['with_all_helper_output']
    assert last['primary']==valid.usable and last['unique']==len(valid.seen)
    decisions=[]
    for phase in (1,2):
        timing=read(work/f'p{phase}.timing.json')
        lo,hi=timing['released'],timing['received']
        assert hi>=lo
        active={}
        for lane in (0,1):
            js=[j for j in batches if j['lane']==lane]
            active[lane]=sum(max(0,min(hi,j['stop'])-max(lo,j['start'])) for j in js)
            assert active[lane] <= hi-lo+.001
        decisions.append(dict(timing=timing,native_wall_during_decision=active,
                              decision=read(work/f'p{phase}.advice.json'),
                              snapshot=read(work/f'p{phase}.snapshot.json')))
    lanes={}
    for lane in (0,1):
        js=[j for j in batches if j['lane']==lane]
        lanes[lane]=dict(batches=len(js),native_wall=sum(j['wall'] for j in js),
                         native_cpu=sum(j['native_cpu'] for j in js),
                         first_start=min(j['start'] for j in js),last_stop=max(j['stop'] for j in js))
    return dict(case=old.name,seed_primary=seed_null,counts=counts,workers=lanes,
                decisions=decisions,batches=batches)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ('lib','old','seed','work','output'):
        ap.add_argument(name,type=Path)
    a=ap.parse_args();write(a.output,audit(a.lib,a.old,a.seed,a.work))
