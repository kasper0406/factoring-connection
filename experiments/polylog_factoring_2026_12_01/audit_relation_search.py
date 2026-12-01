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
from run_relation_search import jobs,prior_paths,read,write,ARMS,HEADER,headers
from rsa120_rows import Rows
from audit_rsa120_budget import all_nullity,native


def full(paths,bad):
    r=Rows(bad,limits=LIMITS); high=[]
    r.ingest(paths,higher_rows=high)
    return r.usable,all_nullity(r,high),len(r.seen),r.raw



def target_index(path, descriptions):
    index=defaultdict(list)
    for key in headers([path]):
        a=descriptions[key]
        for node in a['nodes']:
            index[key[0],node>>30].append(key)
    return index


def compatible(index,point,fields):
    # Native cofactor threads can emit a relation after another q's header.
    # Attribute using the actual divisors and the displayed lattice congruence.
    a,b=point
    hits=set()
    for side,primes in enumerate(fields):
        for p in primes:
            for key in index.get((side,p),()):
                if (a-b*key[2])%key[1]==0:
                    hits.add(key)
    return hits


def audit(lib,old,folder,epoch,recheck=False):
    d=folder/f'r{epoch}'
    polys,bad,_=polys_for(lib,old/'candidates/A.poly')
    base_paths=prior_paths(folder,epoch)
    state=State(bad,base_paths,polys)
    old_graph,old_all,old_unique,_=full(base_paths,bad)
    assert old_graph==state.usable and old_unique==len(state.seen)
    actions=[json.loads(s) for s in (d/'catalog.jsonl').read_text().splitlines()]
    descriptions={(a['side'],a['q'],a['r']):a for a in actions}
    kinds={key:a['kind']+str(a['side']) for key,a in descriptions.items()}
    checked_primes=set()
    for equal in (False,True):
        working=d/'corrected' if recheck else d
        branch=working/'equal' if equal else working
        for arm in (('model',) if recheck else ARMS):
            new_paths=sorted(branch.glob(arm+'-*.rels'))
            seen=set(); smooth=direct=0; certificate=None
            per_class=defaultdict(Counter)
            for path in new_paths:
                targeted=path.name.endswith('-target.rels')
                index=target_index(path,descriptions) if targeted else {}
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
                        fields=[{int(tok,16) for tok in field.split(b',') if tok} for field in line.strip().split(b':')[1:]]
                        matches=compatible(index,point,fields) if targeted else set()
                        if targeted:
                            classes={kinds[key] for key in matches}
                            typ=next(iter(classes)) if len(classes)==1 else 'ambiguous' if classes else 'unassigned'
                        else: typ='ordinary'
                        per_class[typ]['raw']+=1
                        if point in state.seen or point in seen: continue
                        seen.add(point)
                        per_class[typ]['unique']+=1
                        for primes in fields:
                            for p in primes:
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
                                             forced=next(iter(matches)) if len(matches)==1 else None,compatible_targets=sorted(matches))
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
                        certificate=certificate,attempt_classes=per_class,attribution="verified divisors and congruences",purge=result,
                        all_rows_sha256=digest,timing=read(branch/(arm+'.time.json')))
            write(branch/(arm+'.audit.json'),report)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('lib',type=Path);ap.add_argument('old',type=Path);ap.add_argument('folder',type=Path)
    ap.add_argument('round',type=int);ap.add_argument('core',type=int)
    ap.add_argument('--corrected',action='store_true')
    a=ap.parse_args();os.sched_setaffinity(0,{a.core});audit(a.lib,a.old,a.folder,a.round,a.corrected)
