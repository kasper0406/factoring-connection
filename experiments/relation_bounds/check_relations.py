"""Finite consistency tests for the accompanying note. Python 3.10+, standard library."""
from collections import Counter
from math import gcd, isqrt, prod

def factor(n):
    assert n > 0
    f = Counter()
    d = 2
    while d*d <= n:
        while n%d == 0:
            f[d] += 1
            n //= d
        d += 2 if d > 2 else 1
    if n > 1:
        f[n] += 1
    return f

def rank(rows):
    basis = {}
    for row in rows:
        a = {p for p, e in row.items() if e%2}
        while a:
            p = max(a)
            if p not in basis:
                basis[p] = a
                break
            a ^= basis[p]
    return len(basis)

def sweep():
    # Entire menus determined by floor(sqrt(N)). Include one mixed multiplier menu.
    totals = [0]*5
    for b in range(10,110):
        basic = [((b+i)**2,1) for i in range(1,7)]
        mixed = basic[:3] + [(u*u, k) for k in (2,3,5) for u in
                 [next(t for t in range(isqrt(k*b*b)+5,isqrt(k*b*b)+15)
                       if gcd(t,k)==1)]]
        for menu in [basic, mixed]:
            det = [prod(abs(a*l-c*k) for j,(c,l) in enumerate(menu) if j!=i)
                   for i,(a,k) in enumerate(menu)]
            assert all(det)
            for n in range(b*b,(b+1)**2):
                vals = [a-k*n for a,k in menu]
                ff = [factor(v) for v in vals]
                private = [any(e==1 and det[i]%p!=0 for p,e in row.items())
                           for i,row in enumerate(ff)]
                # Check all square subsets independently of the rank calculation.
                hits = 0
                for mask in range(1,1<<len(menu)):
                    ids = [i for i in range(len(menu)) if mask>>i&1]
                    w = prod(vals[i] for i in ids)
                    if isqrt(w)**2==w:
                        hits += 1
                        assert not any(private[i] for i in ids)
                assert hits+1 == 2**(len(menu)-rank(ff))
                totals[0]+=1
                totals[1]+=all(private)
                totals[2]+=rank(ff)==len(menu)
                totals[3]+=hits
                totals[4]+=bool(hits)
    print("menus, all private, independent, square subsets, dependent menus",totals)

def split(N,t,shifts):
    R=prod((t+z)**2-N for z in shifts)
    w=isqrt(R)
    assert w*w==R
    a=prod(t+z for z in shifts)
    return sorted([gcd(a-w,N),gcd(a+w,N)])

def affine():
    y,w=5787,4092
    count=0
    for i in range(85):
        assert y*y-2*w*w==441
        if (y-87)%20==0:
            t=(y-87)//20
            n=t*t-8
            assert (10*t+33)*(20*t+108)==w*w
            a,b=15*t+58-w,15*t+58+w
            assert a*b==25*n and 0<a<b<n
            pair=split(n,t,[5,10])
            assert 1<pair[0]<=pair[1]<n
            if gcd(prod(t+z for z in [1,2,4,8]),n)==1:
                assert split(n,t,[1,2,4,8])==[1,n]
                assert split(n,t,[1,2,4,8,5,10])==pair
            if i==0:
                assert n==81217 and pair==[241,337]
                print("example",t,n,pair)
            count+=1
        y,w=3*y+4*w,2*y+3*w
    print("Pell instances checked",count)

def cuts():
    tests=0
    for h in range(3,10):
        m=2**h
        for n in (1,3,15,77,81217):
            lines={}
            for u in range(1,m,2):
                iv=pow(u,-1,m)
                v=n*iv%m
                slope=-n*iv**2%m
                lines[slope]=(u,v,(n-u*v)//m*iv%m)
            assert len(lines)==m//8
            colls=0
            for s in range(m):
                counts=Counter()
                for a,(u,v,b) in lines.items():
                    t=(a*s+b)%m
                    assert ((u+m*s)*(v+m*t)-n)%(m*m)==0
                    counts[t]+=1
                colls+=sum(c*c for c in counts.values())
            assert colls*2<=len(lines)*m*(h-1)
            tests+=1
    print("modular cut tests",tests)

if __name__=="__main__":
    sweep()
    affine()
    cuts()
