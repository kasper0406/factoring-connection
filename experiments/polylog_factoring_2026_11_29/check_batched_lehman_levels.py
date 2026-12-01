"""Exact reference checks and reproducible workloads for the weighted-level batch."""

from itertools import combinations
from math import isqrt
from random import Random
from time import perf_counter

from flint import fmpz_mod_poly_ctx

from batched_lehman_levels import (
    Run, batch_factor, geometric_values, interval_divisors, progression_run, square24_hits,
)


def reference_squares(n, low, high):
    results = []
    for s in range(max(low, 1+isqrt(24*n-1)), high+1):
        d = s*s - 24*n
        y = isqrt(d)
        if y*y == d:
            results.append(s)
    return results


def check_algebra():
    rng = Random(1229)
    for n in (15, 35, 77, 221):
        for size in range(1, 17):
            roots = [rng.randrange(n) for _ in range(size)]
            width = rng.randrange(1, 32)
            values = geometric_values(fmpz_mod_poly_ctx(n), roots, 2, width, n)
            for i, value in enumerate(values):
                point = pow(2, i, n)
                expected = 1
                for root in roots:
                    expected = expected*(point-root) % n
                assert value == expected

    def with_base(base):
        return lambda bound: base - 1

    for n, stride, runs, mode in (
        (21, 6, [Run(1, 2, 10, 10)], "order multiple"),
        (35, 4, [Run(1, 2, 10, 10)], "local repeat"),
        (77, 1, [Run(1, 1, 18, 1)], "full match"),
        (77, 1, [Run(1, 1, 75, 2), Run(1, 1, 68, 2)], "mixed collisions"),
    ):
        factor, work = batch_factor(n, stride, runs, with_base(2))
        assert 1 < factor < n and n % factor == 0 and work.split == mode, work

    draws = iter((0, 1))  # base 1 retries, base 2 splits
    factor, work = batch_factor(21, 6, [Run(1, 2, 10, 10)], lambda _: next(draws))
    assert 21 % factor == 0 and work.trials == 2
    print("Geometric evaluations, retry and four collision paths verified")


def check_promises():
    rng = Random(29381)
    primes = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]
    squares = blocks = weighted = 0
    for p, q in combinations(primes, 2):
        n = p*q
        cutoff = 6*n + 10
        intervals = [(1, cutoff), (1, 3), (cutoff, cutoff+10)]
        for _ in range(4):
            l, h = sorted(rng.choices(range(1, cutoff), k=2))
            intervals.append((l, h))
        for low, high in intervals:
            hits, _ = square24_hits(n, low, high, rng.randrange)
            assert hits == reference_squares(n, low, high)
            squares += 1
        if p == 2:
            continue
        for _ in range(5):
            low, high = sorted(rng.choices(range(2, n), k=2))
            found, _ = interval_divisors(n, low, high, draw=rng.randrange)
            assert found == [d for d in (p, q) if low <= d <= high]
            blocks += 1

            stride = rng.choice((1, 4, 16, 64))
            a = rng.randint(-5, 5)
            b = rng.choice((-3, 1, 2, 4))
            target = a*p + b*q
            count = rng.randint(1, 30)
            first = target - stride*rng.randrange(count) + rng.randrange(3)
            run = Run(a, b, first, count)
            factor, _ = batch_factor(n, stride, [run], rng.randrange)
            if factor is None:
                assert all(x not in range(first, first+count*stride, stride)
                           for x in (target, a*q + b*p))
            else:
                assert factor in (p, q)
            weighted += 1

            m = rng.choice((2, 4, 8, 16))
            start = p % m or m
            length = (p-start)//m + rng.randrange(10)
            run = progression_run(n, start, m, length)
            target = run.a*p + run.b*q
            assert target in range(run.first, run.first + m*m*run.count, m*m)
    print(f"{squares} literal square intervals, {blocks} divisor intervals, "
          f"{weighted} signed runs and {weighted} dyadic lift checks passed")


def check_scale():
    p, q = 1099511627803, 1651267441717
    n = p*q
    threshold = 1+isqrt(24*n-1)
    print(f"81-bit example N={n}, first admissible S={threshold}")
    for low, width in [(threshold, 2**i) for i in (16, 18, 20, 22)] + [(threshold+2**22, 2**22)]:
        high = low + width - 1
        timer = perf_counter()
        hits, w = square24_hits(n, low, high, Random(1129).randrange)
        batch_time = perf_counter() - timer
        timer = perf_counter()
        assert hits == reference_squares(n, low, high)
        scan_time = perf_counter() - timer
        print(f"{width:8} S values: hits={hits}, babies={w.babies}, giants={w.giants}, "
              f"order checks={w.order_checks}, polynomial degree={w.polynomial_degree}, "
              f"split={w.split or 'none'}, batch {batch_time:.3f}s, scan {scan_time:.3f}s")

    width = 2**30
    hits, w = square24_hits(n, threshold, threshold + width - 1, Random(1129).randrange)
    # Only this large test uses the known factors to generate its reference answer.
    divisors = [c*f for c in (1, 2, 3, 6) for f in (1, p, q, n)]
    wanted = {d + 6*n//d for d in divisors}
    assert hits == sorted(s for s in wanted if threshold <= s < threshold + width)
    print(f"{width} S values: hits={hits}, babies={w.babies}, giants={w.giants}, "
          f"order checks={w.order_checks}, polynomial degree={w.polynomial_degree}")

    for p, q in ((1000003, 1480067), (1000000007, 1599999983)):
        n = p*q
        low, high = 1+isqrt((n-1)//2), isqrt(n)
        hits, w = interval_divisors(n, low, high, draw=Random(4831).randrange)
        assert hits == [p]
        print(f"{n.bit_length()}-bit balanced range: {high-low+1} candidates, "
              f"{w.pieces} pieces, {w.levels} levels, {w.babies} babies, "
              f"{w.giants} giants, split={w.split}")


if __name__ == "__main__":
    check_algebra()
    check_promises()
    check_scale()
