"""Finite consistency tests of the dispersed digit argument. Python 3.10+."""
from collections import Counter
from cmath import exp
from itertools import product
from math import gcd, isqrt, pi, prod


def cube(choices):
    vals = [0]
    for j,c in enumerate(choices):
        vals += [v+c*4**j for v in vals]
    return vals


def energies():
    # Compare exact ordered sums and the carry bound for all masks.
    for n in range(1,8):
        largest = 0
        for c in product((1,2), repeat=n):
            h = cube(c)
            counts = Counter(u+v for u in h for v in h)
            e = sum(k*k for k in counts.values())
            assert e * 4**(n//2) <= 8**n * 3**(n//2)
            assert len({u-v for u in h for v in h}) <= 3**n
            largest = max(largest, e)
        print("digits, masks, largest additive energy", n,2**n,largest)


def reduced():
    # Direct residue frequencies vs reduced-denominator Fourier expansion.
    cases = 0
    for c in [(1,)*7,(2,)*7,(2,1,2,1,2,1,2)]:
        h = cube(c)
        for D in (3,5,9,15,21,35,45,63,105):
            counts = Counter(x%D for x in h)
            reduced_terms = []
            for q in range(1,D+1):
                if D%q:
                    continue
                for a in range(q):
                    if gcd(a,q)!=1:
                        continue
                    w = exp(2j*pi*a/q)
                    f = prod((1+w**(k*4**j%q))/2 for j,k in enumerate(c))
                    reduced_terms.append((q,a,f))
            assert len(reduced_terms)==D
            for b in range(D):
                approx = sum(f*exp(-2j*pi*a*b/q) for q,a,f in reduced_terms)
                assert abs(approx - D*counts[b]/len(h)) < 1e-8
                cases+=1
    print("residue identities", cases)


def odd_support(v):
    assert v
    v=abs(v)
    p,d=2,1
    while p*p<=v:
        if v%p==0:
            power=0
            while v%p==0:
                v//=p
                power+=1
            if power%2:
                d*=p
        p+=1 if p==2 else 2
    return d*v


def adaptive_cells():
    n=6
    base=4**n
    cells={}
    for x in range(base,2*base):
        state=0
        fixed=0
        free=[]
        for j in range(n):
            pos=(state+j)%2
            digit=(x>>(2*j+pos))&1
            fixed+=digit<<(2*j+pos)
            free.append(2 if pos==0 else 1)
            state=2*state+digit
        cells.setdefault((base+fixed,tuple(free)),[]).append(x)
    assert len(cells)==2**n
    rows=obstructed=squares=pair_checks=0
    for (offset, free),cell in cells.items():
        h=cube(free)
        assert sorted(cell)==sorted(offset+z for z in h)
        a=91+offset%7
        menu=[(a*a,1),(4*(a+1)**2,4),((a+2)**2,1),(-a*a,3)]
        flags=[[] for _ in h]
        for i,(A,k) in enumerate(menu):
            g=gcd(A-k*offset,k)
            B=(A-k*offset)//g
            slope=k//g
            S=g*prod(abs(A*l-F*k) for j,(F,l) in enumerate(menu) if j!=i)
            assert S
            occur=Counter()
            for index,z in enumerate(h):
                val=B-slope*z
                d=odd_support(val)
                assert val and abs(val)==d*isqrt(abs(val)//d)**2
                flags[index].append(S%d!=0)
                occur[(d,val>0,z)]=isqrt(abs(val)//d)
                rows+=1
                obstructed+=S%d!=0
            for (d,sign,z),v in occur.items():
                for w in h:
                    if w<=z or (d,sign,w) not in occur:
                        continue
                    u=occur[d,sign,w]
                    assert d*abs(u-v)*(u+v)==slope*(w-z)
                    pair_checks+=1
        for z,cert in zip(h,flags):
            vals=[A-k*(z+offset) for A,k in menu]
            for mask in range(1,1<<len(menu)):
                ids=[i for i in range(len(menu)) if mask>>i&1]
                v=abs(prod(vals[i] for i in ids))
                if isqrt(v)**2==v:
                    assert not any(cert[i] for i in ids)
                    squares+=1
    assert squares and pair_checks and obstructed
    print("leaves, rows, certified, absolute-square subsets, equal-kernel pairs",
          len(cells),rows,obstructed,squares,pair_checks)


if __name__=="__main__":
    energies()
    reduced()
    adaptive_cells()
