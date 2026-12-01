"""Check both public elliptic computations against independent exact or prime-field values."""
from argparse import ArgumentParser
from collections import Counter
from math import factorial, gcd
from random import Random
from time import perf_counter

from flint import fmpq, fmpz, fmpz_poly

from check_derivative_literature import derivative_polynomials, residue
from exceptional_elliptic_sum import balanced_order, factor_balanced, hasse_sum, scaled_derivative


def frobenius_trace(s, a, b):
    return -sum(fmpz((x**3+a*x+b) % s).jacobi(s) for x in range(s))


def jacobi_negative(n):
    return next(d for d in range(2, n) if fmpz(d).jacobi(n) == -1)


def check_small():
    primes = [s for s in range(5, 80) if fmpz(s).is_prime()]
    counts = Counter()
    for a, b in ((-35, -98), (-1, 0), (0, 1), (2, 3)):
        values = derivative_polynomials(fmpz_poly([0, 1]), a, b, 60)
        traces = {s: frobenius_trace(s, a, b) for s in primes}
        for p in primes:
            for q in primes:
                if not p < q <= 2*p-3:
                    continue
                n = p*q
                if gcd(4*a**3+27*b**2, n) != 1:
                    continue
                m = balanced_order(n)
                g = hasse_sum(n, a, b, m)
                assert g == (q*traces[p]+p*traces[q]) % n
                for u in (0, 1, 2, 7):
                    target = fmpq(n*int(values[(m-2)//2](u)), factorial(m))
                    c = scaled_derivative(n, a, b, u, m)
                    assert c == residue(target, n)
                    assert gcd(c, n) % gcd(g, n) == 0
                    counts["exact coefficients"] += 1
                    if gcd(c, n) != gcd(g, n):
                        counts["gcd differs"] += 1
                d = jacobi_negative(n)
                twisted = hasse_sum(n, a*d*d, b*d**3, m)
                local_sign = (q*traces[p]*int(fmpz(d).jacobi(p))
                              + p*traces[q]*int(fmpz(d).jacobi(q))) % n
                assert local_sign == twisted
                affine = (p-traces[p])*(q-traces[q])
                affine_twist = ((p-int(fmpz(d).jacobi(p))*traces[p])
                                * (q-int(fmpz(d).jacobi(q))*traces[q]))
                assert (affine+affine_twist+g+twisted) % n == 0
                divisors = [gcd(x, n) for x in (g, g+twisted, g-twisted)]
                split = any(1 < factor < n for factor in divisors)
                ordinary = int(traces[p] % p != 0) + int(traces[q] % q != 0)
                assert split == (ordinary > 0)
                counts[f"{ordinary} ordinary primes"] += 1
    print(dict(sorted(counts.items())))


def check_examples():
    assert hasse_sum(187, -35, -98, 18) == 68
    assert scaled_derivative(187, -35, -98, 0, 18) == 136
    assert hasse_sum(391, -35, -98, 26) == 136
    assert scaled_derivative(391, -35, -98, 0, 26) == 0
    n = 1_338_943
    m = balanced_order(n)
    d = jacobi_negative(n)
    g = hasse_sum(n, -35, -98, m)
    h = hasse_sum(n, -35*d*d, -98*d**3, m)
    assert (g, h, gcd(n, g+h), gcd(n, g-h)) == (1317381, 26870, 1327, 1009)
    print("Two public evaluations for", n, "give gcds", gcd(n, g+h), gcd(n, g-h))


def check_factor_search():
    rng = Random(292026)
    primes = [s for s in range(5, 200) if fmpz(s).is_prime()]
    count = 0
    for p in primes:
        for q in primes:
            if p < q < 2*p:
                assert factor_balanced(p*q, rng) in (p, q)
                count += 1
    print("Public randomized factor searches:", count)


def benchmark():
    for n in (1_338_943, 156_179_249, 14_999_749_979, 1_500_011_500_021):
        m = balanced_order(n)
        start = perf_counter()
        g = hasse_sum(n, -35, -98, m)
        print(f"N={n} m={m} G={g} gcd={gcd(g,n)} time={perf_counter()-start:.4f}s")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--bench", action="store_true")
    args = parser.parse_args()
    check_small()
    check_examples()
    check_factor_search()
    if args.bench:
        benchmark()
