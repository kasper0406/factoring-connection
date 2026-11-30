"""Cubic NFS root signs via a Gaussian cofactor of the polynomial modulo N."""

import argparse
from collections import Counter
from functools import lru_cache
import json
from math import gcd, isqrt, prod
import subprocess

from flint import fmpz, fmpz_mod_poly_ctx
from gmpy2 import jacobi, next_prime

from check_free_relation_supply import dependencies


def norm_g(z):
    a, b = z
    return a*a+b*b


def remainder_g(z, w):
    a,b = z
    c,d = w
    size = norm_g(w)
    u = (a*c+b*d+size//2)//size
    v = (b*c-a*d+size//2)//size
    return a-u*c+v*d, b-u*d-v*c


def quartic(z, n):
    """Exponent of i in the Gaussian quartic Jacobi symbol (z / n)_4, n=1 mod 4."""
    assert n % 4 == 1
    den = (n, 0)
    e = 0
    while den != (1, 0):
        a,b = remainder_g(z, den)
        if not (a or b):
            raise ValueError('nonunit Gaussian input')
        k = 0
        while (a-b) % 2 == 0:
            a,b = (a+b)//2, (b-a)//2
            k += 1
        rotations = 0
        while not (a % 2 and b % 2 == 0 and (a+b) % 4 == 1):
            a,b = -b,a
            rotations += 1
        c,d = den
        w = (norm_g(den)-1)//4
        e += k*((c-d-1-d*d)//4) - rotations*w
        e += 2*w*((a*a+b*b-1)//4)
        z, den = den, (a,b)
    return e % 4


def oracle_quartic(z,p):
    def mul(u,v):
        a,b=u
        c,d=v
        return (a*c-b*d)%p, (a*d+b*c)%p
    power = (p*p-1)//4
    t = (1,0)
    while power:
        if power & 1:
            t = mul(t,z)
        z = mul(z,z)
        power //= 2
    return [(1,0),(0,1),(p-1,0),(0,p-1)].index(t)


def check_symbol():
    checked = 0
    for p,q in [(3,7),(7,11),(11,19),(31,43),(43,103)]:
        n = p*q
        for a in range(-16,17):
            for b in range(-16,17):
                z = (a,b)
                if gcd(norm_g(z),n) == 1:
                    assert quartic(z,n) == (oracle_quartic(z,p)+oracle_quartic(z,q)) % 4
                    checked += 1
    return checked


@lru_cache(maxsize=65536)
def factors(n):
    return tuple((int(p),e) for p,e in fmpz(abs(n)).factor())


def inputs(number):
    # Setup only: construct inputs with a public root for this fixed, irreducible cubic.
    # Trial inputs reach the prediction routine as (N, m) only.
    seen = set()
    for m in range(100,10000):
        suitable = [p for p,e in factors(m**3-3*m-4) if p>3 and p%4==3 and e==1]
        if len(suitable) != 2:
            continue
        n = prod(suitable)
        if n <= 1000 or n in seen or gcd(6*(m*m-1),n) != 1:
            continue
        seen.add(n)
        yield n,m
        if len(seen) == number:
            return
    raise ValueError('too few inputs')


def public_rows(n,m,bound):
    inv2 = pow(2,-1,n)
    z = (-m*inv2 % n, 18*pow(3*m*m-3,-1,n)*inv2 % n)
    assert (2*z[0]+m) % n == 0 and (4*z[1]**2+12-3*m*m) % n == 0
    probes = []
    prime = 2**16
    while len(probes) < 12:
        prime = int(next_prime(prime))
        roots = fmpz_mod_poly_ctx(prime)([-4,-3,0,1]).roots()
        if roots:
            probes.append((prime,int(roots[0][0])))
    columns = {}
    for b in range(1,14):
        for a in range(-128,129):
            if gcd(a,b) != 1:
                continue
            r = a-m*b
            h = a**3-3*a*b*b-4*b**3
            if gcd(r*h,n) != 1:
                continue
            # A candidate can be quartic-labelled before either integer is factored.
            exponent = quartic(((a-b*z[0])%n,-b*z[1]%n),n)
            rat, alg = factors(r), factors(h)
            if any(p>bound for p,_ in rat+alg):
                continue
            c = sum(e for p,e in rat+alg if jacobi(p,n) == -1)
            assert (c+exponent) % 2 == 0
            bit = ((c+exponent)//2) % 2
            labels = [('r',p) for p,e in rat if e%2]
            labels.extend(('a',p,a*pow(b,-1,p)%p) for p,e in alg if e%2 and p>3)
            for prime,root in probes:
                value = int(jacobi(a-b*root,prime))
                assert value
                if value < 0:
                    labels.append(('character',prime))
            if r < 0:
                labels.append(('sign-r',))
            if h < 0:
                labels.append(('sign-a',))
            parity = sum(1 << columns.setdefault(key,len(columns)) for key in labels)
            yield a,b,r,bit,parity


def verify(n,m,rows,traces,gp):
    commands = ['F=z^3-3*z-4;nf=nfinit(F);Z=Mod(z,F);']
    meta = []
    for trace in traces:
        chosen = [row for i,row in enumerate(rows) if trace>>i & 1]
        r = prod(row[2] for row in chosen)
        x = isqrt(r)
        assert x*x == r
        bit = sum(row[3] for row in chosen)%2
        expression = '*'.join(f'({a}-({b})*Z)' for a,b,*_ in chosen)
        commands.append(f'A={expression};')
        commands.append('if(nfeltissquare(nf,A,&S),S=lift(nfbasistoalg(nf,S));'
                        'if(Mod(S,F)^2!=A,error("wrong root"));'
                        f'print(lift(subst(S,z,Mod({m},{n})))),print("NO"));')
        meta.append((bit,x%n))
    run = subprocess.run([gp,'-qf','-s','120000000'],text=True,input='\n'.join(commands)+'\n',
                         capture_output=True, check=True)
    if run.stderr:
        raise RuntimeError(run.stderr[:2000])
    stats = Counter()
    for reply,(bit,x) in zip(run.stdout.splitlines(),meta,strict=True):
        if reply == 'NO':
            stats['nonsquares'] += 1
            continue
        y = int(reply)
        assert (x*x-y*y)%n == 0 and gcd(x*y,n) == 1
        d = gcd(x-y,n)
        split = 1<d<n
        assert split == bool(bit)
        stats['split' if split else 'trivial'] += 1
    return dict(stats)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--gp',default='gp')
    ap.add_argument('--instances',type=int,default=12)
    args = ap.parse_args()
    print(json.dumps(dict(quartic_checks=check_symbol())))
    for n,m in inputs(args.instances):
        rows = list(public_rows(n,m,113))
        kernel = list(dependencies(row[-1] for row in rows))
        traces = kernel[:32]
        print(json.dumps(dict(n=n,m=m,rows=len(rows),tested=len(traces),
                              **verify(n,m,rows,traces,args.gp))),flush=True)
