"""Find distinct modular roots of the same rough label via positive binary norm representations."""
import json
from itertools import count
from math import gcd, isqrt

from bench_cubic_root_choice import input_number
from check_forced_chords import SEEDS

PREFIXES=(1,4,16,64)


def find(n):
    candidates=0
    first=None
    early_gcds=[]
    labels=[]
    for d in SEEDS:
        root_table={}
        for x in range(1,d+1):
            root_table.setdefault(x*x%d,[]).append(x)
        points=[]
        classes={}
        for k in range(1,33):
            limit=isqrt(k*n-d)
            for r in root_table.get(k*n%d,[]):
                for depth,x in enumerate(range(r, limit+1, d),1):
                    candidates+=1
                    y2=(k*n-x*x)//d
                    y=isqrt(y2)
                    if y*y!=y2:
                        continue
                    assert x*x+d*y*y==k*n and y>0
                    factor=gcd(x*y,n)
                    if 1<factor<n:
                        early_gcds.append(dict(k=k,d=d,x=x,y=y,factor=factor))
                    if factor!=1 or gcd(x,y)!=1:
                        continue
                    a=x*pow(y,-1,n)%n
                    root=min(a,n-a)
                    assert (root*root+d)%n==0
                    point=dict(k=k,x=x,y=y,depth=depth,root=root,examined=candidates)
                    points.append(point)
                    if root not in classes:
                        if classes:
                            assert len(classes)==1
                            other=next(iter(classes))
                            f=gcd(root-other,n)
                            assert 1<f<n and n%f==0
                            if first is None:
                                first=dict(d=d,factor=f,before=classes[other],after=point)
                        classes[root]=point
        labels.append(dict(d=d,points=points,classes=len(classes)))
    prefix_hits={b:any(len({p['root'] for p in label['points'] if p['depth']<=b})==2
                       for label in labels) for b in PREFIXES}
    return dict(candidates=candidates,first=first,labels=labels,early_gcds=early_gcds,
                prefix_hits=prefix_hits)


if __name__=='__main__':
    for bits in (20,24,28,32):
        used=set()
        for i in count():
            # The earlier cohort generator rejects coincident primes or an oversize product.
            try:
                n=input_number(bits,i,'independent-positive-norm-v1')
            except AssertionError:
                continue
            if n in used:
                continue
            used.add(n)
            print(json.dumps(dict(n=n,bits=bits,index=i,**find(n))),flush=True)
            if len(used)==6:
                break
