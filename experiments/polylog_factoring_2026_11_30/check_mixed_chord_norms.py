"""Audit discriminant hits, mixed quadratic norms and a Fermat transfer on the recorded inputs."""
import argparse
import json
from collections import Counter
from math import gcd, isqrt
from pathlib import Path
from random import Random
from flint import fmpz
from check_forced_chords import SEEDS, certify

SMALL_PRIMES=[p for p in range(2,257) if fmpz(p).is_prime()]


def discriminants(row):
    n=row['n']
    hits=Counter()
    small=abs(n).bit_length()==20
    # Independent local check on small targets only. These factors never select a slope.
    primes=[int(p) for p,_ in fmpz(n).factor()] if small else []
    max_roots=0
    for d in SEEDS:
        r,s,S=d,4*d,2*d
        for c in range(isqrt(n)-7,isqrt(n)+10):
            if gcd(c*S,n)!=1:
                continue
            h=c*pow(S,-1,n)%n
            z=h*h%n
            def components(l):
                A=l*l-r-s-z
                B=2*c*l+r*s+(r+s)*z
                q1=(l+h)**2-d
                q2=(l-h)**2-9*d
                assert (A*A-4*B-q1*q2)%n==0
                return B,q1,q2
            for l in range(-3,4):
                factors=components(l)
                g=gcd(factors[0]**2*factors[1]*factors[2],n)
                if 1<g<n:
                    hits[g]+=1
            for p in primes:
                roots=sum((2*c*l+r*s+(r+s)*z)*((l+h)**2-d)*((l-h)**2-9*d)%p==0
                          for l in range(p))
                assert roots<=5
                max_roots=max(max_roots,roots)
    assert hits==Counter(c['factor'] for c in row['search']['proper'] if c['kind']=='discriminant_gcd')
    return dict(exact_hits=sum(hits.values()),max_roots=max_roots if small else None)


def mixed(n):
    rng=Random(f'mixed-norm-v1/{n}')
    stats=Counter()
    for k,l in ((1,2),(2,3),(3,5),(5,7)):
        for _ in range(256):
            a,b,c,d=(rng.randrange(1,2**18) for i in range(4))
            A=a*a+n*(k*b*b-l*c*c)-k*l*d*d
            C=a*a+n*(l*c*c-k*b*b)-k*l*d*d
            B=2*(a*b-l*c*d)
            D=2*(a*c-k*b*d)
            R=A*A-k*n*B*B
            assert R==C*C-l*n*D*D and (A-C)%n==0
            stats['trials']+=1
            if gcd(R,n)!=1:
                assert gcd(a*a-k*l*d*d,n)>1
                stats['nonunit']+=1
                continue
            stats['regular']+=1
            assert gcd(A-C,n)==n and gcd(A+C,n)==1
            remainder=abs(R)
            for p in SMALL_PRIMES:
                while remainder%p==0:
                    remainder//=p
            stats['nonsmooth']+=int(remainder>1)
    return dict(stats)


def fermat_control(n):
    start=isqrt(n)+1
    for j in range(256):
        M=start+j
        t=isqrt(M*M-n)
        if t*t!=M*M-n:
            continue
        U,V=M-t,M+t
        assert U*V==n
        if U==1:
            continue
        z=(1+t)**2+2*U
        result=certify(n,257,t,z,1,reciprocals=True)
        if result['status']=='regular':
            assert (result['plus'],result['minus'])==(U,V)
        return dict(offset=j,U=U,V=V,chords=result)
    return None


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    for line in parser.parse_args().input.read_text().splitlines():
        r=json.loads(line)
        if r['kind']=='target':
            print(json.dumps(dict(n=r['n'],bits=r['bits'],index=r['index'],
                                  discriminants=discriminants(r),mixed=mixed(r['n']),
                                  fermat=fermat_control(r['n']))),flush=True)
