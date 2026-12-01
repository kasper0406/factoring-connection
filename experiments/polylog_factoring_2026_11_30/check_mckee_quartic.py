"""Classify locally admissible multipliers in the cyclic quartic class quotient."""
from functools import lru_cache
from hashlib import sha256
from itertools import count
import json
import sys
from math import gcd, isqrt

from flint import fmpz
from gmpy2 import iroot, jacobi, next_prime
from sympy import isprime, primerange

SIZES = (24, 32, 40, 48)
BOTH = 0


def cohort(tag="mckee-quartic-v1", count_per_group=8, sizes=SIZES):
    for bits in sizes:
        span = 1 << (bits//2-2)
        for promise in (3, 1):
            seen = set()
            for index in count():
                primes = []
                for side in range(2):
                    seed = f'{tag}/{promise}/{bits}/{index}/{side}'.encode()
                    start = 3*span + int.from_bytes(sha256(seed).digest(), 'big') % span
                    p = int(next_prime(start))
                    while p % 4 != promise:
                        p = int(next_prime(p))
                    primes.append(p)
                n = primes[0]*primes[1]
                if primes[0] == primes[1] or n.bit_length() != bits or n in seen:
                    continue
                seen.add(n)
                yield bits, promise, index, n
                if len(seen) == count_per_group:
                    break


def representation(p, weight):
    """Cornacchia for a prime p with -weight a nonzero square modulo p."""
    r = int(fmpz((-weight) % p).sqrtmod(p))
    previous, r = p, min(r, p-r)
    while r*r > p:
        previous, r = r, previous % r
    quotient, rem = divmod(p-r*r, weight)
    y = isqrt(quotient)
    if rem == 0 and y*y == quotient:
        return r, y
    return None


@lru_cache(maxsize=None)
def gaussian_prime(p):
    result = representation(p, 1)
    assert result is not None
    return result


def labels(n):
    base = isqrt(n-int(iroot(n*n, 3)[0]))
    for offset in range(min(256, base)):
        a = base-offset
        d = n-a*a
        if d % 8 == 1 and isprime(d):
            return a, d, offset
    return None


class QuarticTable:
    def __init__(self, d, bound):
        self.d = d
        self.factor = list(range(bound+1))
        self.allowed = bytearray([1])*(bound+1)
        self.sign = {}
        # The prime ideal over 2 has order two.
        self.sign[2] = 1 if representation(d, 32) else -1
        i_mod_d = int(fmpz(d-1).sqrtmod(d))
        for p in primerange(2, bound+1):
            for k in range(p*p, bound+1, p):
                if self.factor[k] == k:
                    self.factor[k] = p
            if p == 2:
                # For d=1 mod 8, -d is not a square modulo 4.
                self.allowed[4::4] = bytes(bound//4)
            elif jacobi(-d, p) == -1:
                self.allowed[p::p] = bytes(bound//p)
            elif p % 4 == 1:
                u, v = gaussian_prime(p)
                self.sign[p] = int(jacobi(u+v*i_mod_d, d))

    def locally_allowed(self, k):
        return self.allowed[k] and jacobi(k, self.d) == 1

    def classify(self, k):
        """Return the possible quartic signs and the number of ideal orientations."""
        sign = 1
        ambiguous = False
        orientations = 1
        while k > 1:
            p = self.factor[k]
            exponent = 0
            while k % p == 0:
                k //= p
                exponent += 1
            if p != 2:
                orientations *= 2
            if p % 4 == 3:
                if exponent % 2:
                    ambiguous = True
                if exponent % 4 == 2:
                    sign = -sign
            elif exponent % 2:
                sign *= self.sign[p]
        return (BOTH if ambiguous else sign), orientations


def ranks(candidates, target, hits):
    results = {}
    for promised in (False, True):
        pool = []
        for k, sign, orientations in candidates:
            if promised and sign not in (BOTH, target):
                continue
            coverage = orientations//2 if promised and sign == BOTH else orientations
            pool.append((-coverage, k))
        for ranked in (False, True):
            ordered = sorted(pool) if ranked else sorted(pool, key=lambda entry: entry[1])
            name = ('promise' if promised else 'blind') + ('_coverage' if ranked else '_increasing')
            first = next((i for i, (_, k) in enumerate(ordered, 1) if k in hits), None)
            results[name] = dict(first=first, size=len(pool))
    return results


def search(n, promise, rank=False):
    seed = labels(n)
    if seed is None:
        return dict(offset=None)
    a, d, offset = seed
    prefix = dict(a=a, d=d, offset=offset)
    if gcd(a, n) != 1:
        return dict(**prefix, seed_factor=gcd(a, n))
    bound = isqrt(4*d//3)
    target = 1 if promise == 1 else -1
    table = QuarticTable(d, bound)
    slots = {-1: 0, 0: 0, 1: 0}
    tests = slots.copy()
    productive = []
    candidates = []
    direct = []
    for k in range(1, bound+1):
        if not table.locally_allowed(k):
            continue
        sign, orientations = table.classify(k)
        if rank:
            candidates.append((k, sign, orientations))
        slots[sign] += 1
        # Enumerate all three buckets to validate the proposed rejection independently.
        root = a*int(fmpz(k).sqrtmod(d)) % d
        limit = isqrt(k*n-d)
        for start in (root, d-root):
            for x in range(start, limit+1, d):
                tests[sign] += 1
                y2 = (k*n-x*x)//d
                y = isqrt(y2)
                if y*y != y2:
                    continue
                common = {g for v in (x, y) if 1 < (g := gcd(v,n)) < n}
                if common:
                    direct.append([k, x, y, sorted(common)])
                if gcd(x,y) != 1 or gcd(x*y,n) != 1:
                    continue
                f = gcd(x-a*y,n)
                if 1 < f < n:
                    productive.append([k, x, y, sign, f])
    result = dict(**prefix, bound=bound, classes=slots, square_tests=tests,
                  target=target, productive=sorted(productive), coordinate_factors=direct)
    if rank:
        result['ranks'] = ranks(candidates, target, {p[0] for p in productive})
    return result


if __name__ == '__main__':
    holdout = sys.argv[1:] == ['--holdout']
    if sys.argv[1:] and not holdout:
        raise SystemExit('usage: check_mckee_quartic.py [--holdout]')
    inputs = cohort('mckee-coverage-v1', 12) if holdout else cohort()
    for bits, promise, index, n in inputs:
        print(json.dumps(dict(bits=bits, promise=promise, index=index, n=n, **search(n, promise, holdout))), flush=True)
