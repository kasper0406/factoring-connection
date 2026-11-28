"""Check first-quarter parity by square tests on odd multiples of N."""

from math import gcd, isqrt, log
from sympy import Poly, Symbol, cyclotomic_poly, primerange


def folded(value, modulus):
    residue = value % modulus
    return min(residue, modulus - residue)


def square_test_sign(n, k, limit):
    """Return (corrected sign, factor). A sign of None means inconclusive."""
    d = folded(4 * k, n)
    last = d * d // n
    baseline = 1 if d % 2 == 0 else -1
    for multiplier in range(1, min(last, limit) + 1, 2):
        square = d * d - multiplier * n
        root = isqrt(square)
        if root * root == square:
            factor = gcd(d - root, n)
            assert 1 < factor < n
            return -baseline, factor
    last_odd = last if last % 2 else last - 1
    if last_odd <= limit:
        return baseline, None
    return None, None


def public_lifts(n, ell, k, base_roots):
    return [
        (delta + ell * ((root - delta) * k % n)) % (n * ell)
        for root in base_roots for delta in (-1, 1)
    ]


def padded_bit(n, ell, limit):
    """Parity excluding 1 on a promised distinct-prime padding, or None."""
    k = pow(ell, -1, n)
    sign, factor = square_test_sign(n, k, limit)
    if sign is None:
        return None, None
    public = public_lifts(n, ell, k, (1, -1))
    quarter_count = sum(1 < x <= n * ell // 4 for x in public)
    return (quarter_count + (sign == -1)) % 2, factor


def control_sign(n, k, mixed):
    def quarter_sign(value):
        return 1 if 4 * folded(value, n) < n else -1

    return quarter_sign((mixed - 1) * k) * quarter_sign((mixed + 1) * k)


def small_controls():
    scales = exceptions = 0
    for p in primerange(3, 50):
        for q in primerange(p + 1, 61):
            n = p * q
            mixed = (1 - 2 * p * pow(p, -1, q)) % n
            odd_sums = [
                (a * p + b * q) // 2
                for a in range(1, q, 2)
                for b in range(1, p, 2)
                if a * p + b * q < n
            ]
            exceptional_d = set(odd_sums)
            assert len(odd_sums) == len(exceptional_d)
            assert min(exceptional_d) == (p + q) // 2
            for k in range(n):
                if gcd(k, n) > 1:
                    continue
                scales += 1
                d = folded(4 * k, n)
                sign = control_sign(n, k, mixed)
                exception = sign != (-1) ** d
                assert exception == (d in exceptional_d)
                measured, factor = square_test_sign(n, k, n)
                assert measured == sign
                assert (factor is not None) == exception
                exceptions += exception
    return scales, exceptions


def prime_controls(p, q, width):
    n = p * q
    mixed = (1 - 2 * p * pow(p, -1, q)) % n
    covered = corrected = 0
    for ell in primerange(n, 2 * n):
        k = pow(ell, -1, n)
        if folded(4 * k, n) > width * isqrt(n):
            continue
        bit, factor = padded_bit(n, ell, width * width)
        roots = public_lifts(n, ell, k, (1, -1, mixed, -mixed))
        assert len(set(roots)) == 8
        assert all(x * x % (n * ell) == 1 for x in roots)
        assert bit == sum(1 < x <= n * ell // 4 for x in roots) % 2
        covered += 1
        corrected += factor is not None
    return covered, corrected


def high_confidence_control(p, q):
    n = p*q
    mixed = (1 - 2*p*pow(p, -1, q)) % n
    width = int(n/log(n))
    primes = covered = mistakes = 0
    for ell in primerange(n, 2*n):
        primes += 1
        k = pow(ell, -1, n)
        d = folded(4*k, n)
        if d <= width:
            covered += 1
            mistakes += control_sign(n, k, mixed) != (-1)**d
    return primes, covered, mistakes


def check_cyclotomic_sum():
    x = Symbol("x")
    cases = 0
    for p, q in ((3, 7), (5, 13), (11, 17), (17, 19)):
        n = p * q
        mixed = (1 - 2 * p * pow(p, -1, q)) % n
        poly = Poly(cyclotomic_poly(n, x), x)
        center = poly.degree() // 2
        coefficients = list(reversed(poly.all_coeffs()))
        for k in range(1, n):
            if gcd(k, n) > 1:
                continue
            distance = folded(4 * k, n)
            cutoff = distance - (n + 1) // 2
            partial_sum = sum(coefficients[:max(0, center + cutoff + 1)])
            mismatch = control_sign(n, k, mixed) != (-1)**distance
            assert partial_sum == int(mismatch)
            cases += 1
    return cases


if __name__ == "__main__":
    print("centered cyclotomic sums", check_cyclotomic_sum())
    print("unit scales and exceptions", small_controls())
    for primes in ((101, 109), (257, 293), (1009, 1013)):
        print(primes, "covered and corrected prime queries", prime_controls(*primes, 4))
    band = high_confidence_control(1009, 1013)
    assert band == (71874, 10262, 412)
    print('primes, inverse-log band, baseline mistakes', band)
