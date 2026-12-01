"""Checks for the rational charts, the winding identity, and the one-wrap predictor."""

import sys
from math import gcd, isqrt
from pathlib import Path
from random import Random

from sympy import isprime, nextprime, primerange, primitive_root

from tangent_square_prefix import _choose_chart, monic_tangent, square_prefix_count

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "polylog_factoring_2026_11_28"))
from half_square_prefix import factor_with_monic


def check_counts(rng):
    comparisons = 0
    for n in range(3, 66, 2):
        for c in range(n):
            histogram = [0] * n
            for x in range(1, (n + 1) // 2):
                histogram[c * x * x % n] += 1
            exact = 0
            for limit in range(n):
                exact += histogram[limit] if limit else 0
                assert square_prefix_count(n, limit, coefficient=c) == exact
                comparisons += 1
    for i in range(800):
        n = 2 * rng.randrange(1, 60000) + 1
        start = rng.randrange(n + 1)
        stop = min(n, start + rng.randrange(1300))
        limit = rng.randrange(n)
        c = rng.choice([1, 2, 3, n, rng.randrange(-2 * n, 2 * n)])
        exact = sum(0 < c * x * x % n <= limit for x in range(start, stop))
        assert square_prefix_count(n, limit, coefficient=c, start=start, stop=stop) == exact
        comparisons += 1
    print("exact prefix-count comparisons", comparisons)


def check_large_chart():
    # Near slope 1/3 the whole geometric window fits in one chart.
    start = 1 << 1021
    n = 6 * start + 1
    length = isqrt(n) // 4
    span, a, q = _choose_chart(n, 1, start)
    assert span >= length - 1 and (a, q) == (1, 3)
    for i in range(32):
        limit = i * n // 32
        exact = 0
        for h in range(3):
            size = (length + 2 - h) // 3
            base = (start + h)**2 % n
            # On t=3u+h the residue equals this increasing quadratic reduced mod n.
            def lifted(u):
                return base + (6 * h - 1) * u + 9 * u**2
            assert lifted(size - 1) < 2 * n
            for wrap in (0, 1):
                def lower_bound(value):
                    lo, hi = 0, size
                    while lo < hi:
                        mid = (lo + hi) // 2
                        if lifted(mid) < value:
                            lo = mid + 1
                        else:
                            hi = mid
                    return lo
                exact += lower_bound(wrap * n + limit + 1) - lower_bound(wrap * n + 1)
        assert square_prefix_count(n, limit, start=start, stop=start + length) == exact
    print("large local chart", n.bit_length(), "modulus bits,", length.bit_length(),
          "window-length bits, 32 cutoffs")


def check_winding():
    checks = 0
    for n in range(3, 102, 2):
        for limit in range(n):
            alternating = sum((-1)**(j + 1) * isqrt(j * n + limit)
                              for j in range(1, n + 1))
            assert alternating == (n + 1) // 2 + isqrt(limit)
            derivative = sum((j % 2) * (isqrt(j * n + limit) - isqrt(j * n))
                             for j in range(n)) % 2
            assert derivative == monic_tangent(n, limit)
            checks += 1
    print("shifted winding and derivative identities", checks)


def check_theta_derivative():
    checks = 0
    for n in range(3, 103, 2):
        # The finite field makes all evaluations exact, including nonprimitive roots.
        stride = 2 * n
        prime = stride + 1
        while not isprime(prime):
            prime += stride
        z0 = pow(int(primitive_root(prime)), (prime - 1) // stride, prime)
        coeffs = [0] * n
        for x in range(1, (n + 1) // 2):
            winding, residue = divmod(x*x, n)
            coeffs[residue] += (-1)**winding * (n - 2*x)
        for j in range(1, stride, 2):
            z = pow(z0, j, prime)
            weighted = sum(x*x * pow(z, x*x, prime) for x in range(1, n))
            value = sum(coeff * pow(z, r, prime) for r, coeff in enumerate(coeffs))
            assert (n * value + weighted) % prime == 0
            checks += 1
    print("exact weighted theta samples", checks)


def check_small_orders():
    # A binary word stores a polynomial mod X^ell-1. Reduction by the
    # cyclotomic factor further identifies the all-ones word with zero.
    def rotate(word, shift, ell):
        shift %= ell
        return ((word << shift) | (word >> (ell - shift))) & ((1 << ell) - 1)

    checks = 0
    for p in primerange(3, 30):
        for q in primerange(3, 30):
            if p == q:
                continue
            n = p*q
            c = next(c for c in range(1, 2*n, 2) if pow(c, (p-1)//2, p) == p-1
                     and pow(c, (q-1)//2, q) == 1)
            for ell in (3, 5, 7, 11, 13, 17):
                if n % ell == 0:
                    continue
                observed = 0
                for x in range(1, (n+1)//2):
                    for coefficient in (1, c):
                        observed ^= 1 << ((coefficient*x*x % n) % ell)
                geometric = observed ^ 1
                target = 1 ^ (1 << (n % ell))
                matches = [v for v in range(1, ell)
                           if (geometric ^ rotate(geometric, v, ell) ^ target)
                           in (0, (1 << ell) - 1)]
                assert matches == [q % ell]
                checks += 1
    print("decoded small-order residues from exact folded histograms", checks)


def check_unreduced_collision():
    left, right = 137*179, 157*199
    assert left.bit_length() == right.bit_length() == 15 and left % 3360 == right % 3360
    def buckets(powers, order):
        word = 0
        for exponent in powers:
            word ^= 1 << (exponent % order)
        return word
    for ell in (3, 5, 7):
        for c in (1, 5):
            a = buckets((c*x*x for x in range(1, left)), 16*ell)
            b = buckets((c*x*x for x in range(1, right)), 16*ell)
            assert a == b
    readings = []
    for n in (left, right):
        word = buckets((c*x*x % n for x in range(1, (n+1)//2) for c in (1, 5)), 3)
        readings.append(word ^ (7 if word & 4 else 0))
    assert readings[0] != readings[1]
    print("unreduced-jet collision", left, right, "folded order-three readings", readings)


def correlation(total, q, offset=0):
    """Exact sign correlation, in runs of the square-root phase."""
    def triangle(v):
        r = v % (2 * q)
        return min(r, 2 * q - r)
    acc = 0
    for x in range(isqrt(offset), isqrt(offset + total - 1) + 1):
        lo = max(0, x * x - offset)
        hi = min(total, (x + 1)**2 - offset)
        acc += (-1)**x * (triangle(hi) - triangle(lo))
    return acc


def check_correlation(rng):
    for i in range(180):
        total = rng.randrange(1, 4000)
        q = rng.randrange(1, 100)
        offset = rng.randrange(total**2)
        exact = sum((-1)**(isqrt(offset + v) + v // q) for v in range(total))
        assert correlation(total, q, offset) == exact
    primes = list(primerange(3, 2000))
    for q in primes:
        score = correlation(q * q, q)
        if q % 4 == 3:
            assert score == 1
        else:
            chi = lambda a: 1 if pow(a, (q - 1) // 2, q) == 1 else -1
            moment = sum(chi(a) * a * a for a in range(1, q))
            assert q * (score - 1) == (8 * chi(2) - 2) * moment
    print("one-wrap identity checked at", len(primes), "odd primes")
    for q in (101, 1009, 10007, 65537):
        p = int(nextprime(q))
        print("one-wrap correlation", p, q, correlation(p * q, q), "/", p * q)


def menu_scores(total, q, coefficients, offset):
    """Target sign totals in each bit bucket, accumulating whole constant runs."""
    def triangle(v):
        r = v % (2*q)
        return min(r, 2*q-r)
    state = 0
    events = {}
    for i, c in enumerate(coefficients):
        start = isqrt(offset // c)
        state |= (start % 2) << i
        for x in range(start + 1, isqrt((offset + total - 1) // c) + 1):
            location = c*x*x - offset
            events[location] = events.get(location, 0) ^ (1 << i)
    buckets = [0] * (1 << len(coefficients))
    previous = 0
    for location, toggle in sorted(events.items()):
        buckets[state] += triangle(location) - triangle(previous)
        state ^= toggle
        previous = location
    buckets[state] += triangle(total) - triangle(previous)
    return buckets


def check_menus(rng):
    for _ in range(160):
        total = rng.randrange(1, 550)
        q = rng.choice([3, 5, 7, 11])
        coefficients = [rng.randrange(1, 15) for _ in range(rng.randrange(1, 6))]
        offset = rng.randrange(8*total)
        direct = [0] * (1 << len(coefficients))
        for limit in range(total):
            state = sum((isqrt((offset + limit) // c) % 2) << i
                        for i, c in enumerate(coefficients))
            direct[state] += (-1)**(limit // q)
        assert direct == menu_scores(total, q, coefficients, offset)
    for q in (101, 1009, 10007, 65537):
        p = int(nextprime(q))
        n = p*q
        buckets = menu_scores(n, q, (1, 2, 3, 4), n)
        print("best four-parity truth table", p, q, sum(map(abs, buckets)), "/", n)


def check_factor_and_coverage(rng):
    for n, expected in [(2**8 * 3**3 * 5**2, {2: 8, 3: 3, 5: 2}),
                        (3*7*11*13, {3: 1, 7: 1, 11: 1, 13: 1}),
                        (11**2 * 13**2, {11: 2, 13: 2}),
                        (1009*1013, {1009: 1, 1013: 1})]:
        assert factor_with_monic(n, monic_tangent, rng) == expected
        print("factorization", n, expected)
    for n in (10007, 100003, 1000003, 10000019, 100000007):
        charts = 0
        start, stop = 1, (n + 1) // 2
        while start < stop:
            span, a, q = _choose_chart(n, 1, start)
            assert (q * span**2 + abs(2 * start * q - a * n) * span <= 2 * n
                    and gcd(a, q) == 1)
            start += span + 1
            charts += 1
        print("full half-input coverage", n, charts, "charts")


if __name__ == "__main__":
    rng = Random(20261129)
    check_counts(rng)
    check_large_chart()
    check_winding()
    check_theta_derivative()
    check_small_orders()
    check_unreduced_collision()
    check_correlation(rng)
    check_menus(rng)
    check_factor_and_coverage(rng)
