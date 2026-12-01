"""Equal-budget Murphy E search, through a verified factor with native CADO 3.0.0."""

import argparse
import ctypes as ct
from functools import partial
from itertools import count
import json
from math import cos, gcd, isfinite, isqrt, log, pi, sin, sqrt
import os
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import fmpz_poly
from gmpy2 import iroot
from bench_cubic_root_choice import RootSelector, input_number, rotated
from bench_native_surplus import trial
from bench_sieve_stopping import polynomial
from square_leading_sign import ELL, square_cubic

ARMS = ('fixed', 'fixed8', 'open1000', 'open961', 'signed8', 'ordinary4', 'signed4')
BUDGET = 20
BOUND = 6000
AREA = BOUND * 2**17  # CADO's area convention for lattice sieve I=9.
ANGLES = 128
ALPHA_BOUND = 2000


class MpzPoly(ct.Structure):
    """CADO 3.0.0 utils/mpz_poly.h, mpz_poly_s."""
    _fields_ = [('alloc', ct.c_uint), ('deg', ct.c_int), ('coeff', ct.c_void_p)]


def signature(fn, result, *args):
    fn.restype = result
    fn.argtypes = args
    return fn


class MurphyScore:
    def __init__(self, root):
        utils = ct.CDLL(str(root / 'utils/libutils.so'))
        poly = ct.CDLL(str(root / 'polyselect/libpolyselect_common.so'))
        ptr = ct.POINTER(MpzPoly)
        self.init = signature(utils.mpz_poly_init, None, ptr, ct.c_int)
        self.clear = signature(utils.mpz_poly_clear, None, ptr)
        self.setcoeff = signature(utils.mpz_poly_setcoeff_int64, None, ptr, ct.c_int, ct.c_int64)
        self.get_alpha = signature(poly.get_alpha, ct.c_double, ptr, ct.c_ulong)
        self.rho = signature(utils.dickman_rho, ct.c_double, ct.c_double)
        self.rational_alpha = self.alpha([0, 1])  # Same for every primitive linear polynomial.
        self.points = [(cos(pi*(i+0.5)/ANGLES), sin(pi*(i+0.5)/ANGLES)) for i in range(ANGLES)]

    def alpha(self, coefficients):
        f = MpzPoly()
        self.init(ct.byref(f), len(coefficients)-1)
        try:
            for i, value in enumerate(coefficients):
                if not -(2**63) <= value < 2**63:
                    raise OverflowError('This benchmark adapter accepts signed 64-bit coefficients.')
                self.setcoeff(ct.byref(f), i, value)
            return self.get_alpha(ct.byref(f), ALPHA_BOUND)
        finally:
            self.clear(ct.byref(f))

    def evaluate(self, m, coeff, skew):
        alpha = self.alpha(coeff)
        xs, ys = sqrt(AREA*skew), sqrt(AREA/skew)
        denom = log(BOUND)
        c0,c1,c2,c3 = coeff
        total = 0
        for cosine, sine in self.points:
            x, y = xs*cosine, ys*sine
            fv = abs(((c3*x+c2*y)*x+c1*y*y)*x+c0*y**3)
            gv = abs(x-m*y)
            alg = self.rho((log(fv)+alpha)/denom) if fv else 1.0
            rat = self.rho((log(gv)+self.rational_alpha)/denom) if gv else 1.0
            total += alg*rat
        score = total/ANGLES
        assert isfinite(score) and 0 < score <= 1
        return score


def centered(x, modulus):
    return (x+modulus//2) % modulus-modulus//2


def candidates(n, leading, period):
    """Yield admissible rotations in a fixed order. No yield estimate enters here."""
    center = int(iroot(n//leading, 3)[0])
    for i in count():
        shift = (i+1)//2 if i % 2 else -(i//2)
        m = center + shift
        residual = n-leading*m**3
        c0 = centered(residual, m)
        residual = (residual-c0)//m
        c1 = centered(residual, m)
        c2 = (residual-c1)//m
        slope = centered(-(3*leading*m+c2), period)
        intercept = centered(-(3*leading*m*m+2*c2*m+c1)-slope*m, period)
        for ds, di in ((0,0),(0,1),(0,-1),(1,0),(-1,0)):
            a, b = slope+period*ds, intercept+period*di
            if period == 2:
                target = -(3*leading*m+c2+a)
                b = centered(target-(3*leading*m*m+2*c2*m+c1)-a*m, 4)+4*di
            coeff = [c0-b*m, c1+b-a*m, c2+a, leading]
            g2 = -(3*leading*m+coeff[2])
            g1 = 3*leading*m*m+2*coeff[2]*m+coeff[1]
            assert sum(c*m**j for j,c in enumerate(coeff)) == n
            if period > 1:
                assert g2 % period == g1 % period == 0
                if period == 2:
                    assert (g2-g1)%4 == 0
                if coeff[2] % ELL == 0 or g2 >= 0 or g1 <= 0:
                    continue
            f = fmpz_poly(coeff)
            if gcd(int(f.discriminant()), n) != 1:
                continue
            factors = f.factor()[1]
            if len(factors) != 1 or factors[0][0].degree() != 3:
                continue
            skew = min(15000, max(10, isqrt(abs(coeff[1])//leading)))
            yield m, coeff, skew


def build(n, arm, root, record):
    start = perf_counter()
    if arm == 'fixed':
        selected = polynomial(n)
    elif arm == 'fixed8':
        selected = rotated(n, partial(square_cubic, allow_even_norms=True))
    else:
        period = {'signed8':8, 'ordinary4':4, 'signed4':4, 'mixed':2, 'mixed-sign':2}.get(arm, 1)
        leading = 1000 if arm == 'open1000' else 961
        scorer = MurphyScore(root)
        scores = []
        choices = []
        for candidate in candidates(n, leading, period):
            choices.append(candidate)
            scores.append(scorer.evaluate(*candidate))
            if len(scores) == BUDGET:
                break
        assert len({(m,tuple(c)) for m,c,s in choices}) == BUDGET
        winner = max(range(BUDGET), key=scores.__getitem__)
        selected = choices[winner]
        record.update(scores=scores, winner=winner)
    m, coeff, skew = selected
    record.update(m=m, coeff=coeff, skew=skew, search_s=perf_counter()-start)
    return selected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cado_lib', type=Path)
    parser.add_argument('--cohort', default='equal-budget-v1')
    parser.add_argument('--bits', nargs='+', type=int, default=[96,104])
    parser.add_argument('--instances', type=int, default=6)
    parser.add_argument('--arms', nargs='+', choices=(*ARMS,'mixed','mixed-sign'), default=ARMS)
    args = parser.parse_args()
    root = args.cado_lib.resolve()
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    for bits in args.bits:
        for i in range(args.instances):
            n = input_number(bits, i, args.cohort)
            arms = list(args.arms)
            Random(f'rotation-search/{args.cohort}/{bits}/{i}').shuffle(arms)
            for arm in arms:
                record = dict(arm=arm, bits=bits, index=i, cohort=args.cohort)
                selector = RootSelector(dyadic_lift=arm=='mixed-sign')
                guided = arm in ('fixed8','signed8','signed4','mixed-sign')
                builder = partial(build, arm=arm, root=root, record=record)
                with TemporaryDirectory() as tmp:
                    for outcome in trial(root, Path(tmp), n, i, multiples=((1,1),),
                                         build_polynomial=builder, rescale_roots=True, column_balancing=True,
                                         select_roots=selector.choose if guided else None):
                        print(json.dumps(dict(**record, **outcome, inspected=selector.inspected,
                                              skipped=selector.skipped, sign_s=selector.seconds)), flush=True)


if __name__ == '__main__':
    main()
