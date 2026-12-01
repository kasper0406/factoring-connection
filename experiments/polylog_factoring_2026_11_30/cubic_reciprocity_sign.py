"""Certify a Hilbert-reciprocity sign for primitive linear rows of a monic cubic."""

import argparse
from collections import Counter
from dataclasses import dataclass
import json
from math import gcd, isqrt, prod
from pathlib import Path
import subprocess
import tempfile

from flint import fmpz, fmpz_mod_poly_ctx, fmpz_poly
from gmpy2 import iroot, jacobi, next_prime

from check_qs_split_character import make_prime


def cubic(n):
    m = int(iroot(n,3)[0])
    v = n-m**3
    c0 = (v+m//2) % m - m//2
    v = (v-c0)//m
    c1 = (v+m//2) % m - m//2
    c2 = (v-c1)//m
    # g(z)=-f(m-z) has z^2 coefficient -(3m+c2), z coefficient f'(m).
    # Rotate by (x-m)(ax+b) to fix those two residues.
    a = (-(3*m+c2)-2+4) % 8-4
    b = (1-(3*m*m+2*m*c2+c1)-a*m+4) % 8-4
    coeff = [c0-b*m,c1+b-a*m,c2+a,1]
    c0,c1,c2,_ = coeff
    assert ((m+c2)*m+c1)*m+c0 == n
    assert -(3*m+c2) % 8 == 2 and (3*m*m+2*c2*m+c1) % 8 == 1
    assert 3*m+c2 > 0 and 3*m*m+2*c2*m+c1 > 0
    return m, coeff


@dataclass
class Relation:
    a: int
    b: int
    rational: int
    bit: int


def classify(n,m,coeff,a,b,rp,ap):
    rational = a-m*b
    c0,c1,c2,_ = coeff
    norm = ((a+c2*b)*a+c1*b*b)*a+c0*b**3
    assert gcd(a,b) == 1 and gcd(rational,n) == 1 and norm % 2
    assert prod(rp) == abs(rational) and prod(ap) == abs(norm)
    u = sum(jacobi(p,n) == -1 for p in rp)
    labels = {('r',p) for p,e in Counter(rp).items() if e % 2}
    t = 0
    for p,e in Counter(ap).items():
        r = a*pow(b,-1,p) % p
        ch = int(jacobi(m-r,p))
        assert ch
        if ch == -1:
            t += e
        if e % 2:
            labels.add(('a',p,r))
    assert (u-t) % 2 == 0
    return Relation(a,b,rational,((u-t)//2) % 2), labels


def masked_weight(numerator, value, small_primes, limit, two_weight=0):
    """Determine a weight modulo four without splitting the odd residual cofactor."""
    known = 0
    for p in small_primes:
        if value % p:
            continue
        negative = two_weight if p == 2 else int(jacobi(numerator,p) == -1)
        while value % p == 0:
            value //= p
            known += negative
    if value == 1:
        return known % 4, 'one'
    if fmpz(value).is_prime():
        return (known+int(jacobi(numerator,value) == -1)) % 4, 'prime'
    root = isqrt(value)
    if root*root == value:
        return (known+2*int(jacobi(numerator,root) == -1)) % 4, 'square'
    if value < (limit+1)**3 and jacobi(numerator,value) == -1:
        return (known+1) % 4, 'two_opposite'
    return None, 'unresolved'


def roots_and_probes(coeff,discriminant):
    q = 2**20
    probes = []
    while len(probes) < 16:
        q = int(next_prime(q))
        roots = fmpz_mod_poly_ctx(q)(coeff).roots()
        if roots and discriminant % q:
            probes.append((q,int(roots[0][0])))
    return probes


def exact_checks(n,m,coeff,rows,deps,gp):
    c0,c1,c2,_ = coeff
    f = f'z^3+({c2})*z^2+({c1})*z+({c0})'
    src = [f'F={f}; nf=nfinit(F); Z=Mod(z,F); n={n};']
    # Split lines keep GP's input parser below its buffer limit.
    src += ['v=vector('+str(len(rows))+');']
    for j,row in enumerate(rows,1):
        src.append(f'v[{j}]=({row.a})-({row.b})*Z;')
    expected = []
    for mask in deps:
        ids = [j for j in range(len(rows)) if (mask>>j)&1]
        rational = prod(rows[j].rational for j in ids)
        x = isqrt(rational)
        assert x*x == rational
        bit = sum(rows[j].bit for j in ids) % 2
        expected.append((x % n,bit))
        src.append('A=1;')
        for start in range(0,len(ids),50):
            src.append('A*='+'*'.join(f'v[{j+1}]' for j in ids[start:start+50])+';')
        src.append('if(!nfeltissquare(nf,A,&y),print("NO"),s=lift(nfbasistoalg(nf,y));'
                   'if(Mod(s,F)^2!=A,error("bad root"));'
                   'if(gcd(denominator(s,1),n)!=1,error("nonunit denominator"));'
                   f'print(lift(subst(s,z,Mod({m},n)))));')
    ret = subprocess.run([gp,'-qf','-s','240000000'],input='\n'.join(src)+'\n',
                         capture_output=True,text=True,check=True)
    if ret.stderr:
        raise RuntimeError(ret.stderr)
    answers = ret.stdout.splitlines()
    assert len(answers) == len(expected)
    results = []
    for (x,bit),ans in zip(expected,answers):
        if ans == 'NO':
            results.append(dict(exact=False,bit=bit))
            continue
        y = int(ans)
        assert (x*x-y*y) % n == 0 and gcd(y,n) == 1
        observed = int(jacobi(x*y,n) == -1)
        assert observed == bit
        d = gcd(x-y,n)
        results.append(dict(exact=True,bit=bit,x=x,y=y,gcd=d,split=1 < d < n))
    return results


def run(n,bin_root,gp,goal):
    m,coeff = cubic(n)
    disc = int(fmpz_poly(coeff).discriminant())
    assert gcd(n,disc) == 1
    probes = roots_and_probes(coeff,disc)
    rows, deps, basis, columns, seen = [], [], {}, {}, set()
    bad_rows, bad_primes = 0, set()
    masked = Counter()
    lim,lpb = 1200,12
    small = []
    p0 = 1
    while (p0 := int(next_prime(p0))) <= lim:
        small.append(p0)
    with tempfile.TemporaryDirectory() as wd:
        p = Path(wd)
        poly,fb,rels = p/'n.poly',p/'fb',p/'rels'
        poly.write_text(f'n: {n}\nskew: {max(10,isqrt(abs(coeff[1])))}\nY0: {-m}\nY1: 1\n'+
                        ''.join(f'c{i}: {c}\n' for i,c in enumerate(coeff)))
        def call(name,*args):
            r = subprocess.run([bin_root/name,*map(str,args)],capture_output=True,text=True)
            if r.returncode:
                raise RuntimeError(r.stdout[-700:]+r.stderr[-700:])
        call('makefb','-poly',poly,'-lim',lim,'-maxbits',lpb,'-out',fb,'-t',1)
        for lo in range(1200,4000,200):
            call('las','-poly',poly,'-fb1',fb,'-lim0',lim,'-lim1',lim,'-lpb0',lpb,'-lpb1',lpb,
                 '-mfb0',17,'-mfb1',17,'-I',8,'-B',15,'-t',1,'-sqside',1,'-q0',lo,'-q1',lo+200,'-out',rels)
            for line in rels.read_text().splitlines():
                if not line or line.startswith('#'):
                    continue
                point,rlist,alist = line.split(':')
                a,b = map(int,point.split(','))
                if (a,b) in seen:
                    continue
                seen.add((a,b))
                rp,ap = ([int(v,16) for v in entry.split(',') if v] for entry in (rlist,alist))
                c0,c1,c2,_ = coeff
                norm = ((a+c2*b)*a+c1*b*b)*a+c0*b**3
                # This pass sees raw values, the trial bound and no LAS factor lists.
                u,cr = masked_weight(n,abs(a-b*m),small,lim,int(jacobi(2,n) == -1))
                t,ca = masked_weight(b*(m*b-a),abs(norm),small,lim)
                composite = cr not in ('prime','one') or ca not in ('prime','one')
                masked['composite_cases'] += composite
                masked['negative_semiprime_cases'] += 'two_opposite' in (cr,ca)
                row,labels = classify(n,m,coeff,a,b,rp,ap)
                if u is not None and t is not None:
                    assert (u-t) % 2 == 0 and ((u-t)//2) % 2 == row.bit
                    masked['resolved'] += 1
                    masked['resolved_composite'] += composite
                    masked['resolved_negative_semiprime'] += 'two_opposite' in (cr,ca)
                hit = {p for p in ap if disc % p == 0}
                bad_primes.update(hit)
                bad_rows += bool(hit)
                word = int(row.rational < 0)
                for i,(q,r) in enumerate(probes,1):
                    w = (a-b*r) % q
                    assert w
                    word |= int(jacobi(w,q) == -1) << i
                for label in labels:
                    j = columns.setdefault(label,len(columns)+len(probes)+1)
                    word |= 1 << j
                mask = 1 << len(rows)
                rows.append(row)
                while word and word.bit_length() in basis:
                    v,s = basis[word.bit_length()]
                    word ^= v
                    mask ^= s
                if word:
                    basis[word.bit_length()] = word,mask
                else:
                    deps.append(mask)
                    if len(deps) == goal:
                        break
            if len(deps) == goal:
                break
    ans = exact_checks(n,m,coeff,rows,deps,gp)
    return dict(n=n,m=m,coeff=coeff,discriminant=disc,rows=len(rows),
                bad_rows=bad_rows,bad_primes=sorted(bad_primes),masked=dict(masked),checks=ans)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('sieve_dir',type=Path)
    ap.add_argument('--gp',default='gp')
    ap.add_argument('--per-class',type=int,default=3)
    ap.add_argument('--dependencies',type=int,default=12)
    args = ap.parse_args()
    for first,second in ((3,3),(3,7),(7,7),(1,5)):
        for j in range(args.per_class):
            # Factors are used solely for constructing and classifying test inputs.
            p,q = make_prime(32,20+j,0,first),make_prime(32,20+j,1,second)
            assert p != q
            out = run(p*q,args.sieve_dir,args.gp,args.dependencies)
            for result in out['checks']:
                if result['exact'] and first % 4 == 3:
                    assert bool(result['bit']) == result['split']
            print(json.dumps(dict(pattern=[first,second],index=j,**out)),flush=True)
