"""Blind checkpoint summaries and per-block replays for a one-large-prime QS pilot."""

import argparse
from collections import Counter
from copy import deepcopy
import json
from math import gcd, isqrt, log, prod
from time import perf_counter_ns

from flint import fmpz
from gmpy2 import is_prime, jacobi

from check_equation_pair_rules import PRIMES, check_root
from check_mckee_quartic import cohort

BOUND = 199
BASE = [p for p in PRIMES if p <= BOUND]
MENU = (1, 3, 5, 7, 11)
WIDTH = 1536
WARM = 384
STALL_WINDOW = 32
PREFIX_CAP = 1536
SIZES = (36, 40)
GROUP_SIZE = 10


class Relations:
    def __init__(self, n):
        self.n = n
        self.rows = []
        self.pivots = {}
        self.large = Counter()
        self.usable = 0
        self.dependencies = 0

    def add(self, x, value):
        """Return a proper factor certificate when a row exposes one."""
        common = gcd(x, self.n)
        if 1 < common < self.n:
            return dict(factor=common, x=x, direct=True)

        if value == 0:
            raise ValueError('a sieve relation needs a nonzero norm')
        parity = {-1} if value < 0 else set()
        remainder = abs(value)
        for p in BASE:
            if remainder == 1:
                break
            while remainder % p == 0:
                parity.symmetric_difference_update((p,))
                remainder //= p
        if remainder > 1:
            if remainder > BOUND**2 or not is_prime(remainder):
                return None
            parity.add(remainder)
            self.large[remainder] += 1
        if remainder == 1 or self.large[remainder] > 1:
            self.usable += 1

        trace = 1 << len(self.rows)
        self.rows.append((x, value))
        while parity:
            pivot = max(parity)
            if pivot not in self.pivots:
                self.pivots[pivot] = (parity, trace)
                return None
            other, other_trace = self.pivots[pivot]
            parity = parity ^ other
            trace ^= other_trace
        self.dependencies += 1
        chosen = [row for i, row in enumerate(self.rows) if trace >> i & 1]
        square = prod(v for _, v in chosen)
        y = isqrt(square)
        assert y*y == square
        x_prod = prod(x for x, _ in chosen) % self.n
        factor = check_root(self.n, x_prod, y)
        if factor is not None:
            assert self.n % factor == 0
            return dict(factor=factor, x=x_prod, y=y % self.n)
        return None


def block(n, k, offset, width):
    start = isqrt(k*n) + 1 + offset
    return range(start, start + width)


def advance(state, k, offset, width):
    n = state.n
    for probes, x in enumerate(block(n, k, offset, width), 1):
        proof = state.add(x, x*x-k*n)
        if proof is not None:
            return probes, proof
    return width, None


def checkpoint(n):
    state = Relations(n)
    for offset in range(0, PREFIX_CAP, STALL_WINDOW):
        usable = state.usable
        probes, proof = advance(state, 1, offset, STALL_WINDOW)
        cursor = offset + probes
        if proof is not None:
            return 'prefix-split', cursor, proof
        if cursor >= WARM and state.usable == usable and 1 in state.large.values():
            return 'stalled', cursor, state
    return 'no-stall', PREFIX_CAP, None


def ease_score(n, k, xs):
    # The state-blind score estimates log size remaining after small-prime
    # division. The odd-prime expectation uses simple roots plus ramified p|k.
    target = k*n
    expected_log = 0.0
    for p in BASE:
        if p == 2:
            # Exact probabilities through 2^8 by enumeration; ignore higher powers.
            expected_log += log(2) * sum(
                sum((r*r-target) % modulus == 0 for r in range(modulus)) / modulus
                for modulus in (2, 4, 8, 16, 32, 64, 128, 256))
        elif target % p == 0:
            expected_log += log(p) / p
        else:
            expected_log += (1 + int(jacobi(target, p))) * log(p) / (p-1)
    values = [x*x-target for x in (xs.start, xs[len(xs)//2], xs[-1])]
    return round(expected_log - sum(log(v) for v in values) / len(values), 5)


def repair_score(n, k, xs, unmatched):
    target = k*n

    # A usable single-large-prime row cannot have two distinct large primes.
    # The proxy therefore excludes both multiple targets and q^2.
    hits = {}
    for q in unmatched:
        if jacobi(target, q) != 1:
            continue
        r = int(fmpz(target % q).sqrtmod(q))
        for root in {r, -r % q}:
            for x in range(xs.start + (root-xs.start) % q, xs.stop, q):
                hits[x] = q if x not in hits else None
    weights = []
    for x, q in hits.items():
        if q is None:
            continue
        cofactor = (x*x-target)//q
        if cofactor % q:
            weights.append(1 / max(1.0, log(cofactor, BOUND))**2)
    return dict(hits=len(weights), repair=round(sum(weights), 5))


def run(tag, mode):
    for bits, promise, index, n in cohort(tag, GROUP_SIZE, SIZES):
        case = f'{bits}-{promise}-{index}'
        status, cursor, data = checkpoint(n)
        record = dict(tag=tag, case=case, n=n, status=status, cursor=cursor)
        if status == 'stalled':
            unmatched = sorted(q for q, count in data.large.items() if count == 1)
            live = unmatched[:32]
            record.update(live=len(unmatched), usable=data.usable, dependencies=data.dependencies)
            options = {}
            for k in MENU:
                offset = cursor if k == 1 else 0
                xs = block(n, k, offset, WIDTH)
                started = perf_counter_ns()
                ease = ease_score(n, k, xs)
                middle = perf_counter_ns()
                option = dict(ease=ease, **repair_score(n, k, xs, live))
                repair_ns = perf_counter_ns() - middle
                if mode == 'replay':
                    option.update(ease_ns=middle-started, repair_ns=repair_ns)
                    branch = deepcopy(data)
                    started = perf_counter_ns()
                    probes, proof = advance(branch, k, offset, WIDTH)
                    option.update(probes=probes, proof=proof, replay_ns=perf_counter_ns()-started,
                                  dependencies=branch.dependencies-data.dependencies)
                options[k] = option
            record['options'] = options
        elif status == 'prefix-split':
            record['proof'] = data
        print(json.dumps(record), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=('blind', 'replay'))
    parser.add_argument('tag')
    args = parser.parse_args()
    run(args.tag, args.mode)
