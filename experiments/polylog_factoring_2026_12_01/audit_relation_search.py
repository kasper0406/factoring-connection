"""Verify each arm against its identical starting graph and retain a cycle certificate."""
import argparse
from collections import Counter,defaultdict
import hashlib
import os
from pathlib import Path
import re
import json
from flint import fmpz
from relation_targets import State,labels,emitted,polys_for,LIMITS
from run_relation_search import jobs,prior_paths,read,write,ARMS,HEADER
from rsa120_rows import Rows
from audit_rsa120_budget import all_nullity,native


def full(paths,bad):
    r=Rows(bad,limits=LIMITS); high=[]
    r.ingest(paths,higher_rows=high)
    return r.usable,all_nullity(r,high),len(r.seen),r.raw


def audit(lib,old,folder,epoch):
    d=folder/f'r{epoch}'
    polys,bad,_=polys_for(lib,old/'candidates/A.poly')
    base_paths=prior_paths(folder,epoch)
    state=State(bad,base_paths,polys)
    old_graph,old_all,old_unique,_=full(base_paths,bad)
    assert old_graph==state.usable and old_unique==len(state.seen)
    actions=[json.loads(s) for s in (d/'catalog.jsonl').read_text().splitlines()]
    kinds={(a['side'],a['q'],a['r']):a['kind']+str(a['side']) for a in actions}
    checked_primes=set()
    for equal in (False,True):
        branch=d/'equal' if equal else d
        for arm in ARMS:
            new_paths=jobs(folder,epoch,arm,equal)
            seen=set(); smooth=direct=0; certificate=None
            per_class=defaultdict(Counter)
            for path in new_paths:
                targeted=path.name.endswith('-target.rels')
                target=None; attempts=set()
                with path.open('rb') as inp:
                    for line in inp:
                        if not line.endswith(b'\n'): continue
                        if line.startswith(b'# Now sieving'):
                            target=tuple(map(int,HEADER.match(line).groups()))
                            typ=kinds[target] if targeted else 'ordinary'
                            if target not in attempts: per_class[typ]['ideals']+=1
                            attempts.add(target)
                            continue
                        if not line.strip() or line.startswith(b'#'):continue
                        assert target is not None
                        point,vec=labels(line,bad,polys)
                        per_class[typ]['raw']+=1
                        if point in state.seen or point in seen: continue
                        seen.add(point)
                        per_class[typ]['unique']+=1
                        for side in line.strip().split(b':')[1:]:
                            for tok in side.split(b','):
                                if not tok: continue
                                p=int(tok,16)
                                if p not in checked_primes:
                                    assert fmpz(p).is_prime()
                                    checked_primes.add(p)
                        if vec is None or len(vec)>2: continue
                        if not vec: smooth+=1;per_class[typ]['smooth']+=1;continue
                        x=vec[0]; y=vec[1] if len(vec)==2 else 0
                        if state.graph.root(x)!=state.graph.root(y):continue
                        direct+=1;per_class[typ]['direct_old']+=1
                        if certificate is None:
                            certificate=dict(fresh=line.decode().strip(),points=state.path(x,y),
                                             forced=target if targeted else None)
            all_paths=base_paths+new_paths
            combined,unrestricted,uniq,raw=full(all_paths,bad)
            primary=combined-old_graph
            assert uniq==old_unique+len(seen) and primary>=smooth+direct
            assert unrestricted-old_all>=primary
            if certificate is not None:
                needed=set(certificate.pop('points'))
                originals=[]
                for l in emitted(base_paths):
                    loc=tuple(map(int,l.split(b':',1)[0].split(b',')))
                    if loc in needed:
                        originals.append(l.decode().strip());needed.remove(loc)
                    if not needed:break
                assert not needed
                certificate['originals']=originals
                par=set()
                for s in originals+[certificate['fresh']]:
                    _,vec=labels(s.encode(),bad,polys)
                    par.symmetric_difference_update(vec)
                assert not par
            dest=branch/(arm+'-filter');dest.mkdir(exist_ok=True)
            src=dest/'input.rels'
            with src.open('wb') as out: out.writelines(emitted(all_paths))
            with src.open('rb') as f: digest=hashlib.file_digest(f,'sha256').hexdigest()
            result=native(lib,old,arm,'A',src,raw,(25,26),150)
            assert result['unique']==uniq
            report=dict(case=folder.name,round=epoch,arm=arm,equal_collection=equal,
                        seed_unique=old_unique,seed_primary=old_graph,seed_all=old_all,
                        unique_new=len(seen),primary=primary,fully_smooth=smooth,direct_old=direct,
                        new_combinations=primary-smooth-direct,all_increment=unrestricted-old_all,
                        certificate=certificate,attempt_classes=per_class,purge=result,
                        all_rows_sha256=digest,timing=read(branch/(arm+'.time.json')))
            write(branch/(arm+'.audit.json'),report)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('lib',type=Path);ap.add_argument('old',type=Path);ap.add_argument('folder',type=Path)
    ap.add_argument('round',type=int);ap.add_argument('core',type=int)
    a=ap.parse_args();os.sched_setaffinity(0,{a.core});audit(a.lib,a.old,a.folder,a.round)
