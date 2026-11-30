"""Recover a mixed class from coarse character readings; build exact reference readings."""
import argparse
from ast import literal_eval
from collections import Counter
from functools import lru_cache
from itertools import product
import json
from math import atan2, cos, gcd, isqrt, prod, sqrt, tau
from subprocess import run

from flint import fmpz
from gmpy2 import jacobi
from sympy import factorint

from check_mckee_quartic import cohort, labels


def pari(gp, program):
    proc = run([gp, '-fq'], input=program+'\n', text=True, capture_output=True, check=True)
    if proc.stderr:
        raise RuntimeError(proc.stderr)
    return [literal_eval(s) for s in proc.stdout.splitlines()]


def presentation(gp, d):
    program = (f'd={d};cl=quadclassunit(-4*d);cyc=cl[2];print(cyc);'
               'forvec(v=vector(#cyc,i,[0,cyc[i]-1]),f=Qfb(1,0,d);'
               'for(i=1,#cyc,f=qfbcomp(f,qfbpow(cl[3][i],v[i])));'
               'print([v,Vec(qfbred(f))]));')
    moduli, *pairs = pari(gp, program)
    forms = {tuple(v): tuple(f) for v, f in pairs}
    assert len(forms) == len(set(forms.values())) == prod(moduli)
    return moduli, forms


def completed_points(n, d, k):
    """Signed solutions z²+d v²=kN. The cohort ensures k is a unit modulo N."""
    if jacobi(k*n, d) != 1:
        return [], 0
    r = int(fmpz(k*n % d).sqrtmod(d))
    limit = isqrt(k*n)
    points = []
    tests = 0
    for residue in (r, d-r):
        for z in range(residue, limit+1, d):
            tests += 1
            v2 = (k*n-z*z)//d
            v = isqrt(v2)
            if v*v == v2:
                assert z*v != 0
                points.extend((sz*z,sv*v) for sz, sv in product((-1,1), repeat=2))
    return points, tests


def representations(form, points, n):
    k, b, c = form
    result = []
    for z,v in points:
        u, rem = divmod(z-(b//2)*v, k)
        if not rem:
            assert k*u*u+b*u*v+c*v*v == n
            result.append((z,v))
    return result


def combine(a,b,sign,moduli):
    return tuple((x+sign*y) % m for x,y,m in zip(a,b,moduli))


def decode(moduli, reading):
    """The only dependence on the unknown class is via the supplied readings."""
    @lru_cache(maxsize=None)
    def real(u):
        return (reading(u)-2)/2

    axes = []
    reference = None
    for i,m in enumerate(moduli):
        seq = [tuple((pow(2,j,m) if axis == i else 0) for axis in range(len(moduli)))
               for j in range(m.bit_length()+1)]
        axes.append(seq)
        if reference is None:
            reference = next((u for u in seq if abs(real(u)) <= 0.75), None)
    if reference is None:
        coords = [0 if real(seq[0])>0 else m//2 for seq,m in zip(axes,moduli)]
        return tuple(coords), real.cache_info().misses

    sine_ref = sqrt(1-real(reference)**2)
    coords = []
    for seq,m in zip(axes,moduli):
        lift = 0
        for j,u in enumerate(seq):
            imag = (real(combine(reference,u,-1,moduli))-real(combine(reference,u,1,moduli)))/(2*sine_ref)
            phase = atan2(imag, real(u))/tau % 1
            scale = 1 << j
            lift = phase if j == 0 else (round(scale*lift-phase)+phase)/scale
        coords.append(round(m*lift) % m)
    return tuple(coords), real.cache_info().misses


def cosine(u,t,moduli):
    denominator = prod(moduli)
    numerator = sum(x*y*(denominator//m) for x,y,m in zip(u,t,moduli)) % denominator
    return cos(tau*numerator/denominator)


def search(n,gp):
    seed = labels(n)
    if seed is None:
        return dict(offset=None)
    a,d,offset = seed
    if gcd(a,n)>1:
        return dict(a=a,d=d,offset=offset,seed_factor=gcd(a,n))
    moduli,forms = presentation(gp,d)
    points_by_k = {}
    square_tests = 0
    packet = {}
    for coord,form in forms.items():
        k = form[0]
        if k not in points_by_k:
            points, tests = completed_points(n,d,k)
            points_by_k[k] = points
            square_tests += tests
        count = len(representations(form,points_by_k[k],n))
        assert count%2 == 0
        if count:
            packet[coord] = count//2
    assert sum(packet.values()) == 4

    def reading(u):
        value = sum(count*cosine(u,t,moduli) for t,count in packet.items())
        return round(8*value)/8

    coord,queries = decode(moduli,reading)
    form = forms[coord]
    # Rerun just the recovered class, independently of the reference support.
    points, terminal_tests = completed_points(n,d,form[0])
    split = None
    for z,v in representations(form,points,n):
        f = gcd(z-a*v,n)
        if 1<f<n:
            split = f
            break
    assert split
    return dict(a=a,d=d,offset=offset,moduli=moduli,h=len(forms),k_values=len(points_by_k),
                square_tests=square_tests,packet=[[t,c] for t,c in packet.items()],
                queries=queries,coord=coord,form=form,terminal_tests=terminal_tests,factor=split)


def verify(row,gp):
    n = row['n']
    seed = labels(n)
    if seed is None:
        assert row['offset'] is None
        return
    a,d,_ = seed
    if 'seed_factor' in row:
        assert 1 < row['seed_factor'] == gcd(n,a) < n
        return
    p,q = sorted(factorint(n))
    assert p*q == n and p!=q
    mixed = (a+p*((-2*a*pow(p,-1,q))%q))%n
    forms = presentation(gp,d)[1]
    reduced = set()
    for k in range(1,isqrt(4*d//3)+1):
        for b in range(-(k//2),k//2+1):
            c,rem = divmod(b*b+d,k)
            if rem or c<k or (b<0 and (2*abs(b)==k or c==k)):
                continue
            reduced.add((k,2*b,c))
    assert reduced == set(forms.values()) and len(reduced) == row['h']
    roots = (a,(-a)%n,mixed,(-mixed)%n)
    commands = [f'print(Vec(qfbred(Qfb({n},{2*r},{(r*r+d)//n}))));' for r in roots]
    reduced = [tuple(f) for f in pari(gp,'\n'.join(commands))]
    assert Counter(reduced) == {forms[tuple(t)]:c for t,c in row['packet']}
    assert tuple(row['form']) in reduced[2:] and row['factor'] in (p,q)
    tag = 2
    while jacobi(tag,n) != -1:
        tag += 1
    signs = [int(jacobi(tag,v)) for v in (p,q)]
    assert signs[0] == -signs[1]
    prime_forms = []
    for v in (p,q):
        t = a % v
        prime_forms.append(f'print(Vec(qfbred(Qfb({v},{2*t},{(t*t+d)//v}))));')
    inverse_lookup = {f:t for t,f in forms.items()}
    pt,qt = [inverse_lookup[tuple(f)] for f in pari(gp,'\n'.join(prime_forms))]
    moduli = row['moduli']
    assert not any(combine(pt,qt,1,moduli))
    tagged = tuple((signs[0]*u+signs[1]*v) % m for u,v,m in zip(pt,qt,moduli))
    assert forms[tagged] in reduced[2:]


def stress():
    checks = 0
    for moduli in ((2,), (3,4), (8,12), (7,15,4), (31,32), (127,), (256,)):
        for target in product(*(range(m) for m in moduli)):
            inverse = tuple(-x % m for x,m in zip(target,moduli))
            for pattern in range(4):
                def reading(u):
                    direction = 1 if pattern==0 or (pattern>=2 and (sum((i+pattern)*v for i,v in enumerate(u))%3)==0) else -1
                    return 2+2*cosine(u,target,moduli)+direction/16
                found,_ = decode(moduli,reading)
                assert found in (target,inverse)
                checks += 1
    return checks


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gp',default='gp')
    parser.add_argument('--verify')
    args = parser.parse_args()
    inputs = cohort('mckee-character-v1',6,(20,26,32))
    if args.verify:
        with open(args.verify) as source:
            rows = [json.loads(line) for line in source]
        assert [(r['bits'],r['promise'],r['index'],r['n']) for r in rows] == list(inputs)
        for row in rows:
            verify(row,args.gp)
        print('Verified',len(rows),'cohort records and',stress(),'adversarial-error decoding cases.')
    else:
        for bits,promise,index,n in inputs:
            print(json.dumps(dict(bits=bits,promise=promise,index=index,n=n,**search(n,args.gp))),flush=True)
