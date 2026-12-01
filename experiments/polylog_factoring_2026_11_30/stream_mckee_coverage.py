"""Generate and test the exact top class-coverage prefix without scanning all k."""
from heapq import heappop, heappush, merge
from itertools import islice
import json
from math import gcd, isqrt
import sys

from flint import fmpz
from gmpy2 import jacobi, next_prime

from check_mckee_quartic import BOTH, QuarticTable, cohort, gaussian_prime, labels, representation

LIMIT = 64


class CoverageStream:
    def __init__(self, d, bound, target):
        self.d = d
        self.bound = bound
        self.target = target  # None for the ranking without a factor-residue promise
        self.states = 0
        self.prime_trials = 0
        self.next_primes = {}
        self.signs = {}
        if target is not None:
            self.signs[2] = 1 if representation(d, 32) else -1
            self.i_mod_d = int(fmpz(d-1).sqrtmod(d))

    def next_split(self, previous):
        if previous not in self.next_primes:
            p = int(next_prime(previous))
            while True:
                self.prime_trials += 1
                if jacobi(-self.d, p) == 1:
                    break
                p = int(next_prime(p))
            self.next_primes[previous] = p
        return self.next_primes[previous]

    def sign(self, k, factors):
        if self.target is None:
            return None
        sign = self.signs[2] if k % 2 == 0 else 1
        for p, exponent in factors:
            if p % 4 == 3:
                if exponent % 2:
                    return BOTH
                if exponent % 4 == 2:
                    sign = -sign
            elif exponent % 2:
                if p not in self.signs:
                    u,v = gaussian_prime(p)
                    self.signs[p] = int(jacobi(u+v*self.i_mod_d, self.d))
                sign *= self.signs[p]
        return sign

    def tier(self, primes):
        # All k with precisely these many distinct odd split prime factors,
        # in ascending numerical order. The smallest possible tuple starts the heap.
        start = 1
        for p in primes:
            start *= p
        heap = [(start, tuple((p, 1) for p in primes))]
        seen = {start}

        def enqueue(k, factors):
            if k <= self.bound and k not in seen:
                seen.add(k)
                heappush(heap, (k, factors))

        while heap:
            k, factors = heappop(heap)
            self.states += 1
            if jacobi(k, self.d) == 1:
                yield k, self.sign(k, factors)
            if k % 2:
                enqueue(2*k, factors)
            for i, (p, exponent) in enumerate(factors):
                if k*p <= self.bound:
                    enqueue(k*p, factors[:i]+((p, exponent+1),)+factors[i+1:])
                successor = self.next_split(p)
                if i+1 < len(factors) and successor >= factors[i+1][0]:
                    continue
                value = (k//p**exponent)*successor**exponent
                if value <= self.bound:
                    enqueue(value, factors[:i]+((successor, exponent),)+factors[i+1:])

    def ranked(self):
        product = 1
        primes = []
        p = 2
        while True:
            p = self.next_split(p)
            if p*product > self.bound:
                break
            primes.append(p)
            product *= p
        deferred = []
        for j in range(len(primes), -1, -1):
            # An ambiguous candidate of the previous tier has half its classes
            # in the target coset. It ties the fixed-sign candidates of this tier.
            previous, deferred = deferred, []
            pool = merge(previous, self.tier(primes[:j]), key=lambda entry: entry[0])
            for k, sign in pool:
                if sign == self.target:
                    yield k
                elif sign == BOTH:
                    deferred.append((k, self.target))


def check_prefix(n, a, d, candidates):
    tests = 0
    hits = []
    for rank, k in enumerate(candidates, 1):
        root = a*int(fmpz(k).sqrtmod(d)) % d
        for start in (root, d-root):
            for x in range(start, isqrt(k*n-d)+1, d):
                tests += 1
                y2 = (k*n-x*x)//d
                y = isqrt(y2)
                if y*y != y2 or gcd(x,y) != 1 or gcd(x*y,n) != 1:
                    continue
                factor = gcd(x-a*y, n)
                if 1 < factor < n:
                    hits.append([rank, k, x, y, factor])
    return tests, hits


def exact_prefix(table, bound, target):
    ordering = []
    for k in range(1, bound+1):
        if not table.locally_allowed(k):
            continue
        sign, count = table.classify(k)
        if target is not None:
            if sign not in (BOTH, target):
                continue
            if sign == BOTH:
                count //= 2
        ordering.append((-count, k))
    return [k for _, k in sorted(ordering)[:LIMIT]]


def experiment(n, promise, verify):
    seed = labels(n)
    if seed is None:
        return dict(offset=None)
    a, d, offset = seed
    if gcd(a, n) != 1:
        return dict(offset=offset, seed_factor=gcd(a,n))
    bound = isqrt(4*d//3)
    result = dict(a=a, d=d, offset=offset, bound=bound)
    table = QuarticTable(d, bound) if verify else None
    for arm, target in [('blind',None), ('promised',1 if promise == 1 else -1)]:
        stream = CoverageStream(d,bound,target)
        candidates = list(islice(stream.ranked(), LIMIT))
        if verify:
            assert candidates == exact_prefix(table, bound, target)
        tests, hits = check_prefix(n,a,d,candidates)
        result[arm] = dict(k=candidates, states=stream.states, prime_trials=stream.prime_trials,
                           square_tests=tests, hits=hits)
    return result


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--verify-holdout']):
        raise SystemExit('usage: stream_mckee_coverage.py [--verify-holdout]')
    verify = bool(sys.argv[1:])
    inputs = cohort('mckee-coverage-v1', 12) if verify else cohort('mckee-stream-v1', 8, (56,64,80))
    for bits, promise, index, n in inputs:
        print(json.dumps(dict(bits=bits, promise=promise, index=index, n=n,
                              **experiment(n, promise, verify))), flush=True)
