"""Check derivative values, first-zero thresholds, and whole-sequence recurrence ranks."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations_with_replacement
from math import comb, gcd, prod
from time import perf_counter

from flint import fmpz, fmpz_mod_mat, fmpz_mod_ctx, fmpz_mod_poly_ctx

from check_cm_derivative_value import derivative_polynomial, legendre_cm_algebra
from elliptic_resolvent import derivative_value, scalar_value
from elliptic_prefix import first_threshold, prefix_pair, transition


def direct_scalar(n, lam, order, u):
    coefficients = [2]
    for _ in range((order - 1) // 2):
        new = [0] * (len(coefficients) + 1)
        for j, c in enumerate(coefficients):
            if j:
                new[j - 1] += 2*j*(2*j+1)*lam*c
            new[j] -= 4*(j+1)**2*(1+lam)*c
            new[j + 1] += 2*(2*j+3)*(j+2)*c
        coefficients = [v % n for v in new]
    value = 0
    for c in reversed(coefficients):
        value = (value*u + c) % n
    return value


def check_values():
    comparisons = 0
    for n, lam in ((9, 2), (25, -1), (35, 3), (55, 7), (143, 10)):
        for order in (1, 3, 5, 7, 13, 21, 33, 69, 111):
            for u in (0, 1, lam, 2, 7):
                assert scalar_value(n, lam, order, u) == direct_scalar(n, lam, order, u)
                comparisons += 1
    print("scalar derivative comparisons", comparisons)
    comparisons = 0
    for n, disc, orders in ((35, -4, (5, 19, 421)), (65, -3, (17, 43)),
                            (119, -15, (23, 53)), (175, -4, (9, 41))):
        base, relation = legendre_cm_algebra(n, disc)
        for order in orders:
            _, polynomial = derivative_polynomial(n, disc, order)
            for u in (0, 1, 4):
                value = base.zero()
                for c in reversed(polynomial):
                    value = u * value + c
                result = derivative_value(base, relation, order, u)
                assert result == value
                if n == 35 and order == 421:
                    print("full reduction N=35, order=421, u, gcd", u, gcd(n, *map(int, result)))
                comparisons += 1
    print("CM algebra derivative comparisons", comparisons)


def local_threshold(p, lam):
    h = (p - 1) // 2
    hasse = sum(comb(h, i)**2 * pow(lam, i, p) for i in range(h + 1))
    return h if hasse % p == 0 else p


def check_prefix():
    comparisons = 0
    for n, lam in ((25, 2), (77, -1), (121, 3), (13*17*19, 7)):
        now, prev = 1, 0
        for i in range(110):
            a, b = transition(i, lam)
            now, prev = (a*now + b*prev) % n, now
            assert prefix_pair(n, lam, i) == (now, prev)
            comparisons += 1
    primes = [p for p in range(3, 75) if fmpz(p).is_prime()]
    counts = {"inputs": 0, "ties": 0}
    for p, q in combinations_with_replacement(primes, 2):
        n = p*q
        for lam in (-1, 3, 5, 11):
            if gcd(n, lam*(lam-1)) != 1:
                continue
            expected = [local_threshold(s, lam) for s in (p, q)]
            r, factor = first_threshold(n, lam)
            assert r == min(expected) and 1 < factor < n and n % factor == 0
            counts["inputs"] += 1
            counts["ties"] += (p != q and expected[0] == expected[1])
    for n in (3**4 * 7, 11*13*17, 17**3):
        r, factor = first_threshold(n, -1)
        assert 1 < factor < n and n % factor == 0
    print("prefix comparisons", comparisons, "factoring checks", counts, "plus 3 higher-multiplicity inputs")


def check_rank():
    comparisons = 0
    for p in (5, 7, 11, 13, 17, 19, 23, 29):
        h = (p - 1) // 2
        for lam in (2, 3, -1):
            moments = [direct_scalar(p, lam, 2*k+1, 0) * pow(2, -1, p) % p
                       for k in range(2*h + 1)]
            ring = fmpz_mod_ctx(p)
            for r in (h, h+1):
                entries = [moments[i+j] for i in range(r) for j in range(r)]
                det = int(fmpz_mod_mat(r, r, entries, ring).det())
                expected = prod(pow(4*j*(j+1)*(2*j+1)**2*lam, r-j, p)
                                for j in range(1, r)) % p
                assert det == expected and (det != 0) == (r == h)
                comparisons += 1
    print("Hankel determinant comparisons", comparisons)


def coordinate_ranks(p, lam):
    base = fmpz_mod_poly_ctx(p)
    x = base.gen()
    f = x * (x-1) * (x-lam)
    df, ddf = f.derivative(), f.derivative().derivative()
    h = (p - 1) // 2
    hasse = (-1)**h * sum(comb(h, i)**2 * pow(lam, i, p) for i in range(h + 1)) % p
    denominator = 1 - hasse*x**h
    coordinates = list(range(p))
    moments = []
    m = base.one()
    for _ in range(h):
        moments.append(m.multipoint_evaluate(coordinates))
        m = 2*ddf*m + 6*df*m.derivative() + 4*f*m.derivative().derivative()
    assert m == hasse
    ranks = []
    for values in zip(*moments):
        numerator = base(list(values))
        if hasse:
            ranks.append(h - denominator.gcd(numerator).degree())
        else:
            ranks.append(1 + numerator.degree())
    return ranks, hasse


def check_coordinates():
    counts = Counter()
    for p in range(5, 74):
        if not fmpz(p).is_prime():
            continue
        h = (p - 1) // 2
        for lam in range(2, p):
            ranks, hasse = coordinate_ranks(p, lam)
            assert all(ranks[u] == h for u in (0, 1, lam))
            assert min(ranks) >= (h + 1) // 2
            for rank in ranks:
                counts[bool(hasse), h - rank] += 1
    print("coordinate counts by (ordinary, rank deficit)", sorted(counts.items()))
    ranks, hasse = coordinate_ranks(101, 62)
    assert hasse and ranks[23] == 48
    print("ordinary coordinate of rank 48 with h=50 at p=101, lambda=62, u=23")


def check_division_example():
    n, u = 35, 12
    assert (u**3 - u) % n == 1
    value = scalar_value(n, -1, 35, u)
    assert value == 28 and gcd(value, n) == 7
    sizes = [1 + sum((y*y - x**3 + x) % p == 0 for x in range(p) for y in range(p))
             for p in (5, 7)]
    assert sizes == [8, 8] and gcd(n, 8) == 1
    print("Kiepert example: derivative", value, "local group sizes", sizes)


def benchmark():
    n = 1_000_003 * 1_000_033
    print("order,direct_seconds,determinant_seconds")
    for k in (128, 256, 512, 1024, 2048, 4096):
        order = 2*k+1
        start = perf_counter()
        expected = direct_scalar(n, 3, order, 7)
        mid = perf_counter()
        assert expected == scalar_value(n, 3, order, 7)
        end = perf_counter()
        print(f"{order},{mid-start:.4f},{end-mid:.4f}", flush=True)
    start = perf_counter()
    r, divisor = first_threshold(n, 3)
    print(f"first threshold={r}, divisor={divisor}, seconds={perf_counter()-start:.4f}")

    print("CM degree 6: order,repo_direct_seconds,determinant_seconds")
    base, relation = legendre_cm_algebra(n, -4)
    for order in (513, 1025, 2049, 4097):
        start = perf_counter()
        _, coefficients = derivative_polynomial(n, -4, order)
        expected = base.zero()
        for c in reversed(coefficients):
            expected = 7*expected + c
        mid = perf_counter()
        assert derivative_value(base, relation, order, 7) == expected
        end = perf_counter()
        print(f"{order},{mid-start:.4f},{end-mid:.4f}", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--bench", action="store_true")
    args = parser.parse_args()
    if args.bench:
        benchmark()
    else:
        check_values()
        check_prefix()
        check_rank()
        check_coordinates()
        check_division_example()
