"""Check the half-system identities against literal square histograms."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import factorial, gcd, isqrt
from random import Random

from sympy import factorint, jacobi_symbol, nextprime

from half_square_prefix import (
    contrast_from_factors,
    dyadic_word,
    factor_with_monic,
    monic_scan,
    prime_from_small_denominators,
    scaled_fraction_from_monic,
    scaled_from_monic,
    split_monic,
    split_normalized,
)


@lru_cache(maxsize=256)
def scan_table(n, c=1):
    jumps = bytearray(n)
    for x in range(1, (n + 1) // 2):
        jumps[c * x * x % n] ^= 1
    jumps[0] = 0
    for j in range(1, n):
        jumps[j] ^= jumps[j - 1]
    return jumps


def local_table(n, factors, c):
    jumps = bytearray(n)
    for p, e in factors:
        power = p**e
        cofactor = n // power
        for b in range(1, power):
            unit = b
            even = True
            while unit % p == 0:
                unit //= p
                even = not even
            if even and pow(c * cofactor * unit % p, (p - 1) // 2, p) == 1:
                jumps[b * cofactor] = 1
    for z in range(1, n):
        jumps[z] ^= jumps[z - 1]
    return jumps


def factor_known_raw(n, factors, c, limit):
    answer = 0
    for p, e in factors:
        other = n // p**e
        bound = limit // other
        while bound:
            count = bound - bound // p
            unit_factorial = pow(-1, bound // p, p)
            for i in range(2, bound % p + 1):
                unit_factorial = unit_factorial * i % p
            prod = pow(c * other, count, p) * unit_factorial % p
            answer ^= (count & 1) ^ int(pow(prod, (p - 1) // 2, p) == p - 1)
            bound //= p * p
    return answer


def small(limit):
    rng = Random(38021)
    checks = Counter()
    minimum = (Fraction(1), 0)
    bad = []
    for n in range(3, limit + 1, 2):
        fs = tuple(factorint(n).items())
        table = scan_table(n)
        assert table == local_table(n, fs, 1)
        for c in {1, 2, n - 1, rng.randrange(1, n)}:
            if gcd(c, n) != 1:
                continue
            scaled = scan_table(n, c)
            assert scaled == local_table(n, fs, c)
            public_word = dyadic_word(n, c, lambda _, k, L: scaled[L] ^ table[L])
            expected = 0
            for p, e in fs:
                if pow(c, (p - 1) // 2, p) == p - 1:
                    for i in range(1, e + 1):
                        expected ^= p**i
            assert public_word == expected
            checks["words"] += 1
            for L in range(n):
                assert scaled[L] ^ table[L] == contrast_from_factors(n, fs, c, L)
                checks["contrast_cutoffs"] += 1
            for L in {0, n - 1, rng.randrange(n)}:
                assert factor_known_raw(n, fs, c, L) == scaled[L]
                checks["factorial_checks"] += 1
        if len(fs) > 1:
            frac = Fraction(sum(table), n)
            minimum = min(minimum, (frac, n))
            assert frac >= Fraction(1, 192)

            def monic(m, L):
                assert m == n
                checks["raw_oracle_calls"] += 1
                return table[L]

            for _ in range(4):
                divisor = split_monic(n, monic, rng)
                assert 1 < divisor < n and n % divisor == 0
                checks["raw_splits"] += 1
            if not any(table[n >> j] for j in range(1, n.bit_length())):
                bad.append(n)
    print(
        "literal and local comparisons",
        dict(checks),
        "minimum odd density",
        minimum,
        "examples with zero at all monic dyadics",
        bad[:8],
        flush=True,
    )


def padding():
    rng = Random(23093)
    checks = 0
    largest = 0
    for n in range(3, 160, 2):
        for c in range(1, n):
            if gcd(c, n) != 1:
                continue
            L = rng.randrange(n)
            calls = []

            def monic(m, t):
                calls.append((m, t))
                return scan_table(m)[t]

            result = scaled_from_monic(n, c, L, monic)
            assert result == scan_table(n, c)[L]
            assert all(m <= n * n for m, t in calls)
            largest = max(largest, len(calls))
            checks += 1
    print("Euclidean padding", checks, "max monic calls", largest, flush=True)


def dyadic_padding():
    # The coprime padding law works at a common relative cutoff for any
    # coprime odd factors, even if both are composite and have square factors.
    count = 0
    for n, d in ((9, 25), (35, 27), (15, 49), (23, 77), (121, 45)):
        for den in (2, 4, 8, 16, 32, 64, 128):
            for a in range(1, den, 2):
                lhs = scan_table(n * d)[n * d * a // den]
                rhs = scan_table(n, d)[n * a // den] ^ scan_table(d, n)[d * a // den]
                assert lhs == rhs
                count += 1
    print("common fractional cutoffs", count, flush=True)


def scaling():
    rng = Random(1277)
    for bits in (32, 64, 128, 256, 512, 1024):
        a = bits // 2
        p = int(nextprime((1 << (a - 1)) + rng.randrange(1 << (a - 2))))
        q = int(nextprime((1 << (a - 1)) + rng.randrange(1 << (a - 2))))
        assert p != q
        n = p * q
        c = 2
        while jacobi_symbol(c, n) != -1:
            c += 1
        calls = 0

        def oracle(_, k, L):
            nonlocal calls
            calls += 1
            return contrast_from_factors(n, ((p, 1), (q, 1)), k, L)

        word = dyadic_word(n, c, oracle)
        assert word in (p, q) and calls == n.bit_length() - 1
        dyadic_calls = calls
        calls = 0
        assert prime_from_small_denominators(n, c, oracle) == word
        assert calls < 2 * (n.bit_length() + (2 * n.bit_length() + 2).bit_length())
        print(
            "factored-reference semiprime",
            n.bit_length(),
            "dyadic queries",
            dyadic_calls,
            "small-denominator queries",
            calls,
            "exact selected prime bits",
            word.bit_length(),
            flush=True,
        )
    for fs in (
        ((101, 4), (103, 3), (109, 2)),
        ((5, 11), (7, 12), (13, 9), (41, 6)),
        ((101, 1), (103, 1), (107, 1), (109, 1), (113, 1), (127, 1)),
    ):
        n = 1
        for p, e in fs:
            n *= p**e

        def oracle(_, k, L):
            return contrast_from_factors(n, fs, k, L)

        for _ in range(12):
            d = split_normalized(n, oracle, rng)
            assert 1 < d < n and n % d == 0
        print("repeated or many-prime reconstruction", n.bit_length(), fs, flush=True)


def fourier_projectors():
    from flint import nmod_poly
    from sympy import cyclotomic_poly, divisors, Poly, symbols

    x = symbols("x")
    checked = 0
    for n in (9, 15, 27, 35, 45, 63, 77, 105, 225, 315):
        polys = {
            d: nmod_poly(
                [int(a) % 2 for a in Poly(cyclotomic_poly(d, x), x).all_coeffs()[::-1]],
                2,
            )
            for d in divisors(n)
        }
        modpoly = nmod_poly([1] + [0] * (n - 1) + [1], 2)
        monic = scan_table(n)
        for c in (2, 7, 11, 17, n - 1):
            if gcd(c, n) != 1:
                continue
            scaled = scan_table(n, c)
            prefix = [a ^ b for a, b in zip(monic, scaled)]
            jump = nmod_poly([0] + [prefix[t] ^ prefix[t - 1] for t in range(1, n)], 2)
            assert (jump * jump - jump) % modpoly == 0
            for d, cycl in polys.items():
                assert jump % cycl == nmod_poly([int(jacobi_symbol(c, d) == -1)], 2)
                checked += 1
    print("exact primitive-order Fourier values", checked, flush=True)


def cap_and_reciprocity_checks():
    from sympy import primerange

    cap_checks = reciprocity_checks = quartic_checks = 0
    for n in range(3, 60, 2):

        def cap(h):
            return sum(
                x * x <= n * y + h - 1
                for x in range(1, (n + 1) // 2)
                for y in range(n + 1)
            )

        baseline = cap(1)
        for limit, parity in enumerate(scan_table(n)):
            assert (cap(limit + 1) - baseline) % 2 == parity == monic_scan(n, limit)
            cap_checks += 1

    for p in primerange(3, 50):
        for q in primerange(p + 1, 2 * p):
            n = p * q
            root_limit = isqrt(2 * n)
            assert root_limit // p == root_limit // q == 1
            for c in (1, 2, n - 1):
                symbol = int(jacobi_symbol(c, n))
                crossing = -1 if (p % 4, q % 4) == (3, 3) else 1
                table = scan_table(n, c)
                assert (-1) ** table[root_limit] == symbol * crossing
                for limit in range(n):
                    k = limit // p
                    if k != limit // q:
                        continue
                    assert (-1) ** table[limit] == (symbol * crossing) ** k * int(
                        jacobi_symbol(factorial(k), n)
                    )
                    reciprocity_checks += 1
                fourth = 1
                for prime in (p, q):
                    if pow(c * c % prime, (prime - 1) // gcd(4, prime - 1), prime) != 1:
                        fourth = -fourth
                assert (-1) ** (
                    table[n // 2] ^ scan_table(n)[n // 2]
                ) == symbol * fourth
                quartic_checks += 1
    print(
        "parabolic cap, equal floor and quartic checks",
        cap_checks,
        reciprocity_checks,
        quartic_checks,
        flush=True,
    )


def full_factoring():
    rng = Random(99124)
    cases = list(range(1, 1502)) + [2**40, 3**13, 77**6, 2**10 * 3**7 * 11**3 * 13]
    for n in cases:
        factors = factor_with_monic(n, lambda m, t: scan_table(m)[t], rng)
        assert factors == factorint(n)
    print(
        "complete factorizations with input-only parity tables", len(cases), flush=True
    )


def small_denominator_tables():
    from sympy import primerange

    checks = fractional_checks = 0
    random = Random(90134)
    for n in range(3, 150, 2):
        for denominator in range(2, 23):
            numerator = random.randrange(denominator)
            c = random.randrange(1, n)
            if gcd(c, n) != 1:
                continue

            def monic(m, limit):
                permitted = {m - 1}
                for a in (numerator, denominator - numerator):
                    permitted.update((m * a // denominator, (m * a - 1) // denominator))
                assert limit in permitted and 0 <= limit < m <= n * n
                return scan_table(m)[limit]

            parity = scaled_fraction_from_monic(n, c, numerator, denominator, monic)
            assert parity == scan_table(n, c)[n * numerator // denominator]
            fractional_checks += 1
    for p in primerange(3, 40):
        for q in primerange(p + 1, 100):
            n = p * q
            if n % 12 == 7:
                candidate = scan_table(n)[n // 3] ^ scan_table(n, n - 1)[n // 3]
                has_root = any((x * x + 3) % n == 0 for x in range(n))
                assert (candidate == 0) == has_root
            for c in (2, 3, 5, 7, n - 1):
                if jacobi_symbol(c, n) != -1:
                    continue
                raw, scaled = scan_table(n), scan_table(n, c)
                recovered = prime_from_small_denominators(
                    n, c, lambda _, k, L: raw[L] ^ scaled[L]
                )
                assert recovered == (p if jacobi_symbol(c, p) == -1 else q)
                assert (
                    prime_from_small_denominators(
                        n, c, monic=lambda m, L: scan_table(m)[L]
                    )
                    == recovered
                )
                checks += 1
    print(
        "small-denominator input-only reconstructions, strict cutoff checks",
        checks,
        fractional_checks,
        flush=True,
    )


def fixed_native():
    # All parity tables here use the input alone and cost linear time and space.
    for n in (500131, 8697541, 15030229, 3**4 * 11**3, 5 * 13 * 17 * 43):
        table = scan_table(n)
        calls = 0

        def oracle(m, L):
            nonlocal calls
            assert m == n
            calls += 1
            return table[L]

        d = split_monic(n, oracle, Random(9229 + n))
        assert 1 < d < n and n % d == 0
        print(
            "unfactored full table",
            n,
            "factor",
            d,
            "calls",
            calls,
            "odd prefixes",
            sum(table),
            "table bytes",
            len(table),
            flush=True,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=1001)
    parser.add_argument("--scale", action="store_true")
    parser.add_argument("--native", action="store_true")
    args = parser.parse_args()
    small(args.limit)
    padding()
    dyadic_padding()
    fourier_projectors()
    cap_and_reciprocity_checks()
    full_factoring()
    small_denominator_tables()
    if args.native:
        fixed_native()
    if args.scale:
        scaling()
