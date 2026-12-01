"""Time ordinary and reciprocity-guided native CADO runs on fresh Blum semiprimes."""

import argparse
from hashlib import sha256
from functools import lru_cache, partial
import json
from math import gcd, isqrt
import os
from pathlib import Path
import random
import tempfile
from time import perf_counter

from flint import fmpz_mod_poly_ctx, fmpz_poly
from gmpy2 import iroot, jacobi, next_prime

from bench_native_surplus import trial
from bench_sieve_stopping import polynomial
from cubic_reciprocity_sign import cubic
from square_leading_sign import ELL, LEADING as SQUARE_LEADING, square_cubic, pole_weight


def input_number(bits,index,cohort):
    half = bits//2
    def prime(side, residue):
        seed = sha256(f'root-choice/{cohort}/{bits}/{index}/{side}'.encode()).digest()
        start = 3*(1<<(half-2)) + int.from_bytes(seed,'big') % (1<<(half-2))
        while (candidate := int(next_prime(start))) % 8 != residue:
            start = candidate
        return candidate
    p,q = prime(0,3), prime(1,3 if index%2==0 else 7)
    assert p != q and (p*q).bit_length() == bits
    return p*q


def rotated(n,builder=cubic):
    m,c = builder(n)
    assert gcd(n,int(fmpz_poly(c).discriminant())) == 1
    return m,c,min(15000,max(10,isqrt(abs(c[1])//c[3])))


def balanced(n,leading=1):
    m = int(iroot(n//leading,3)[0])
    residual = n-leading*m**3
    coeff = []
    for _ in range(2):
        digit = (residual+m//2) % m - m//2
        coeff.append(digit)
        residual = (residual-digit)//m
    coeff += [residual,leading]
    return m,coeff,min(15000,max(10,isqrt(abs(coeff[1])//leading)))


class RootSelector:
    def __init__(self, *, dyadic_lift=False):
        self.dyadic_lift = dyadic_lift
        self.skipped = 0
        self.inspected = 0
        self.seconds = 0

    def choose(self, chunks, directory, count, n, m, coeff):
        start = perf_counter()
        extra_weight = None
        if self.dyadic_lift:
            from mixed_dyadic import row_weight_builder
            extra_weight = row_weight_builder(n, m, coeff)
        raw = {}
        for path in chunks:
            for line in path.read_text().splitlines():
                if line and not line.startswith('#'):
                    pair,rat,alg = line.split(':')
                    a,b = map(int,pair.split(','))
                    raw[a,b] = rat,alg

        @lru_cache(None)
        def rational_negative(p):
            j = jacobi(p,n)
            assert j
            return int(j==-1)

        @lru_cache(None)
        def algebraic_negative(p,r):
            j = jacobi(m-r,p)
            assert j
            return int(j==-1)

        @lru_cache(None)
        def dyadic_negative():
            # In the (1,2) dyadic splitting case only the linear place
            # can divide a primitive row. Its residue modulo 8 decides the sign.
            c0,c1,c2,c3 = coeff
            roots = [r for r in (1,3,5,7)
                     if (((c3*(m-r)+c2)*(m-r)+c1)*(m-r)+c0) % 8 == 0]
            assert len(roots) == 1 and roots[0] in (1,5)
            return int(roots[0] == 5)

        @lru_cache(None)
        def bit(a,b):
            if b == 0:
                rr = fmpz_mod_poly_ctx(a)(coeff).roots()
                at_infinity = coeff[3] == SQUARE_LEADING and a == ELL
                assert len(rr) == (2 if at_infinity else 3) and all(e==1 for _,e in rr)
                v = rational_negative(a)-sum(algebraic_negative(a,int(r)) for r,_ in rr)
                if at_infinity:
                    v -= int(jacobi(coeff[2],a) == -1)
            else:
                rat,alg = raw[a,b]
                v = sum(rational_negative(int(token,16)) for token in rat.split(',') if token)
                valuation = 0
                for token in alg.split(','):
                    if token:
                        p = int(token,16)
                        if p == ELL and coeff[3] == SQUARE_LEADING:
                            valuation += 1
                        elif p == 2:
                            v -= dyadic_negative()
                        else:
                            v -= algebraic_negative(p,a*pow(b,-1,p)%p)
                if coeff[3] == SQUARE_LEADING:
                    v -= pole_weight(n,m,coeff[2],a,b,valuation)
            if extra_weight is not None:
                v -= extra_weight(a,b)
            assert v%2==0
            return (v//2)%2

        self.seconds += perf_counter()-start
        for j in range(count):
            start = perf_counter()
            points = (directory / f'sq.{j:03d}').read_text().splitlines()
            label = sum(bit(*map(int,line.split())) for line in points) % 2
            self.seconds += perf_counter()-start
            self.inspected += 1
            if label:
                yield j
            else:
                self.skipped += 1


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cado_lib',type=Path)
    parser.add_argument('--bits',type=int,nargs='+',default=[96,104])
    parser.add_argument('--instances',type=int,default=6)
    parser.add_argument('--cohort',default='comparison-v1')
    parser.add_argument('--arms',nargs='+',choices=('old','monic','rotated','tagged','square','srotate','stag','even','even-tag'),
                        default=['old','monic','rotated','tagged'])
    args = parser.parse_args()
    even_norm_cubic = partial(square_cubic, allow_even_norms=True)
    rotated_even_norm = partial(rotated, builder=even_norm_cubic)
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    for bits in args.bits:
        for i in range(args.instances):
            n = input_number(bits,i,args.cohort)
            arms = args.arms.copy()
            random.Random(f'cubic-order/{bits}/{i}').shuffle(arms)
            for arm in arms:
                builder = {'old':polynomial, 'monic':balanced, 'rotated':rotated, 'tagged':rotated,
                           'square':lambda n:balanced(n,SQUARE_LEADING),
                           'srotate':lambda n:rotated(n,square_cubic),
                           'stag':lambda n:rotated(n,square_cubic),
                           'even':rotated_even_norm, 'even-tag':rotated_even_norm}[arm]
                select = RootSelector()
                with tempfile.TemporaryDirectory() as tmp:
                    for r in trial(args.cado_lib.resolve(),Path(tmp),n,i,multiples=((1,1),),
                                   build_polynomial=builder,rescale_roots=True,select_roots=select.choose if arm in ('tagged','stag','even-tag') else None):
                        print(json.dumps(dict(arm=arm,bits=bits,index=i,sign_seconds=select.seconds,
                             skipped=select.skipped,inspected=select.inspected,**r)),flush=True)
