"""Measure coverage of distance-dependent odd-multiplier profiles."""

from math import gcd, isqrt

from sympy import primerange


def folded(value, modulus):
    residue = value % modulus
    return min(residue, modulus - residue)


def lower_odd(numerator, denominator):
    value = numerator // denominator
    return max(1, value if value % 2 else value - 1)


def clipped_profile(n):
    midpoint = isqrt(n) + 1
    half_gap = isqrt(midpoint * midpoint - n)
    assert half_gap and midpoint * midpoint - half_gap * half_gap == n
    gap = 2 * half_gap
    prime_sum = 2 * midpoint
    height = isqrt(isqrt(n**3))

    def multiplier(d):
        scaled = min(folded(prime_sum * d, gap * n), gap * height)
        return lower_odd((gap * d) ** 2 - scaled**2, gap * gap * n)

    return multiplier, gap, prime_sum, height


def inspect(p, q):
    n = p * q
    upper = n // 2
    mixed = (1 - 2 * p * pow(p, -1, q)) % n
    candidates = {
        "top": lambda d: lower_odd(d * d, n),
        "slope": lambda d: lower_odd(3 * d, 8),
    }
    cutoff, gap, prime_sum, height = clipped_profile(n)
    candidates["clipped"] = cutoff
    eligible = {}
    for ell in primerange(n, 2 * n):
        d = folded(4 * pow(ell, -1, n), n)
        eligible[d] = eligible.get(d, 0) + 1

    for name, multiplier in candidates.items():
        variation = hits = prime_hits = forced = 0
        previous = multiplier(1)
        for d in range(1, upper + 1):
            m = multiplier(d)
            variation += abs(m - previous)
            previous = m
            if gcd(d, n) > 1:
                continue
            square = d * d - n * m
            hit = square >= 0 and isqrt(square) ** 2 == square
            e = folded(mixed * d, n)
            assert hit == (e < d and e % 2 != d % 2 and m * n == d * d - e * e)
            if hit:
                assert 1 < gcd(d - isqrt(square), n) < n
                hits += 1
                prime_hits += eligible.get(d, 0)

            if name == "clipped" and d % gap == 0 and d >= n // 4:
                quotient, remainder = divmod(prime_sum * (d // gap), n)
                if quotient % 2 and remainder <= height and remainder < d:
                    assert hit
                    forced += 1

        radius = max(1, isqrt((upper * upper + n * variation) // p))
        # sqrt(2) < 3/2 gives a rational upper bound in the path estimate.
        assert (hits - radius - 2) * 2 * radius * p <= (
            3 * (2 * radius * upper + upper * upper + n * variation)
        )
        if name == "clipped":
            assert variation <= 2 * upper + upper * upper // n + (
                2 * height * height * (2 + prime_sum // (2 * gap)) // n
            )
        print(n, name, variation, hits, prime_hits, forced)


def check_smooth_window(p, q, width):
    """Try a window around M(d)=3d^2/(4N), whose square root profile is d/2."""
    n = p * q
    mixed = (1 - 2 * p * pow(p, -1, q)) % n
    hits = 0
    for d in range(1, n // 2 + 1):
        if gcd(d, n) > 1:
            continue
        e = folded(mixed * d, n)
        centered = 3 * d * d
        first = max(1, -((4 * n * width - centered) // (4 * n)))
        last = (centered + 4 * n * width) // (4 * n)
        found = False
        for multiplier in range(first if first % 2 else first + 1, last + 1, 2):
            square = d * d - n * multiplier
            if square >= 0 and isqrt(square) ** 2 == square:
                assert 1 < gcd(d - isqrt(square), n) < n
                found = True
        expected = e < d and (e - d) % 2 and abs(d * d - 4 * e * e) <= 4 * n * width
        assert found == bool(expected)
        if found:
            assert (2 * e - d) ** 2 <= 4 * n * width
            hits += 1
    return hits


if __name__ == "__main__":
    print("N profile variation distance_hits prime_hits forced_subfamily")
    for first, second in ((101, 109), (257, 263), (503, 509), (1009, 1013)):
        inspect(first, second)
    print("smooth window at 101 * 109, width 4:", check_smooth_window(101, 109, 4))
