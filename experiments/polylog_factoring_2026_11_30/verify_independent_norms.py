"""Verify every saved representation by a separate enumeration in y; summarize root collisions."""
import argparse
import json
from collections import Counter
from math import gcd, isqrt
from pathlib import Path


def in_window(p,n,d,t):
    # |x-(j/4)sqrt(kN)| <= t*d for one of five fixed values of j.
    x,k=p['x'],p['k']
    lower=max(0,4*(x-t*d))**2
    upper=(4*(x+t*d))**2
    return any(lower<=j*j*k*n<=upper for j in range(5))


def verify(row):
    n=row['n']
    for label in row['labels']:
        d=label['d']
        expected=set()
        for k in range(1,33):
            for y in range(1,isqrt((k*n-1)//d)+1):
                x2=k*n-d*y*y
                x=isqrt(x2)
                if x*x==x2 and gcd(x,y)==gcd(x*y,n)==1:
                    expected.add((k,x,y))
        points=label['points']
        assert expected=={(p['k'],p['x'],p['y']) for p in points} and len(points)==len(expected)
        for p in points:
            root=p['root']
            assert (root**2+d)%n==0 and (p['x']*pow(p['y'],-1,n))%n in (root,n-root)
        assert len({p['root'] for p in points})==label['classes']
    first=row['first']
    assert bool(first)==any(label['classes']>1 for label in row['labels'])
    if first:
        d=first['factor']
        assert 1<d<n and n%d==0
        assert gcd(first['before']['root']-first['after']['root'],n)==d


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('path',type=Path)
    rows=[json.loads(s) for s in parser.parse_args().path.read_text().splitlines()]
    assert len(rows)==len({r['n'] for r in rows})==24
    assert Counter(r['bits'] for r in rows)=={b:6 for b in (20,24,28,32)}
    for r in rows:
        verify(r)
    for bits in (20,24,28,32):
        rr=[r for r in rows if r['bits']==bits]
        def success(r,t):
            return any(len({p['root'] for p in l['points'] if in_window(p,r['n'],l['d'],t)})>1
                       for l in r['labels'])
        print(json.dumps(dict(bits=bits,points=sum(len(l['points']) for r in rr for l in r['labels']),
                    hits=sum(bool(r['first']) for r in rr),candidates=sum(r['candidates'] for r in rr),
                    prefix={t:sum(r['prefix_hits'][str(t)] for r in rr) for t in (1,4,16,64)},
                    five_centers={t:sum(success(r,t) for r in rr) for t in (1,4,16,64)})))
