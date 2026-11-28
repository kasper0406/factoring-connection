"""Check the binary linear complexity of scaled quarter-root parity."""

from math import gcd, isqrt
from random import Random


def polynomial_gcd(a, b):
    """Polynomial gcd over F_2, with the coefficient of X^i in bit i."""
    while b:
        while a and a.bit_length() >= b.bit_length():
            a ^= b << (a.bit_length() - b.bit_length())
        a, b = b, a
    return a


def primes_below(bound):
    return [
        n for n in range(3, bound, 2)
        if all(n % d for d in range(3, isqrt(n) + 1, 2))
    ]


def quarter_sequence(p, q, check_box):
    n = p * q
    limit = n // 4
    mixed = (1 - 2 * p * pow(p, -1, q)) % n

    def folded_quarter(value):
        return 0 < value <= limit or n - limit <= value < n

    bits = 0
    for c in range(n):
        bit = folded_quarter(c) ^ folded_quarter(c * mixed % n)
        if gcd(c, n) != 1:
            assert not bit
        elif check_box:
            count = sum(
                1 for a in range(1, limit + 1)
                if gcd(a, n) == 1 and 1 <= c * c * pow(a, -1, n) % n <= limit
            )
            assert bit == count % 2
        bits |= bit << c
    return bits


def diagonal_sum_polynomial(n, mixed):
    """Ihat(h)^2 K(h,h), evaluated as a polynomial in the phase."""
    period_mask = (1 << n) - 1
    window = sum(1 << ((-2 * a) % n) for a in range(1, n // 4 + 1))
    result = 0
    for root in (1, -1, mixed, -mixed):
        shift = 2 * root % n
        result ^= ((window << shift) & period_mask) | (window >> (n - shift))
    return result


def check_extensions(p, q):
    n = p * q
    bits = quarter_sequence(p, q, False)
    period = (1 << n) | 1
    # This factor of X^N+1 vanishes precisely at the imprimitive phases.
    short_phases = ((1 << p) - 1) ^ (((1 << p) - 1) << q)
    nonunits = [c for c in range(n) if gcd(c, n) > 1]
    m, k = (p - 1) // 2, (q - 1) // 2
    per_quadrant = (k + isqrt(k * k + 16 * k * m * (m - 1))) // 2
    random = Random(n)
    for sample in range(10):
        modified = bits
        for c in nonunits:
            if sample == 0 or random.getrandbits(1):
                modified ^= 1 << c
        all_zeros = polynomial_gcd(modified, period)
        imprimitive_zeros = polynomial_gcd(all_zeros, short_phases)
        primitive_zero_count = all_zeros.bit_length() - imprimitive_zeros.bit_length()
        assert primitive_zero_count <= 4 * per_quadrant


def main():
    checked = 0
    boxes = 0
    for p in primes_below(75):
        for q in primes_below(90):
            if p >= q:
                continue
            n = p * q
            check_box = n <= 120
            bits = quarter_sequence(p, q, check_box)
            # (X^p+1)(X^q+1)/(X+1) in characteristic two.
            expected = ((1 << p) - 1) ^ (((1 << p) - 1) << q)
            actual = polynomial_gcd(bits, (1 << n) | 1)
            assert actual == expected
            assert n - (actual.bit_length() - 1) == (p - 1) * (q - 1)
            mixed = (1 - 2 * p * pow(p, -1, q)) % n
            diagonal = diagonal_sum_polynomial(n, mixed)
            assert polynomial_gcd(diagonal, (1 << n) | 1) == expected
            assert diagonal & 1 == (bits >> 1) & 1
            checked += 1
            boxes += check_box * (p - 1) * (q - 1)
    fixtures = [(47, 59), (61, 71), (71, 83)]
    for p, q in fixtures:
        check_extensions(p, q)
    print(f"{checked} spectra, {boxes} inverse boxes, {10 * len(fixtures)} extensions")


if __name__ == "__main__":
    main()
