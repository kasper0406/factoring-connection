"""Direct, slow reference for one value of an elliptic derivative over an unfactored modulus."""

from math import comb, gcd

from flint import fmpz_mod_poly_ctx, fmpz_poly


def legendre_cm_algebra(n, discriminant):
    """Pull the integer Hilbert class polynomial back along the Legendre j-map."""
    ring = fmpz_mod_poly_ctx(n)
    t = ring.gen()
    numerator = 256 * (1 - t + t**2)**3
    denominator = t**2 * (1 - t)**2
    class_poly = fmpz_poly.hilbert_class_poly(discriminant)
    degree = class_poly.degree()
    relation = sum(int(c) * numerator**i * denominator**(degree - i)
                   for i, c in enumerate(class_poly))
    relation *= pow(int(relation.leading_coefficient()), -1, n)
    return ring, relation


def derivative_polynomial(n, discriminant, order=None):
    ring, relation = legendre_cm_algebra(n, discriminant)
    t = ring.gen()
    if order is None:
        order = 2 * n * relation.degree() + 1
    if order < 1 or order % 2 == 0:
        raise ValueError("expected a positive odd derivative order")
    coefficients = [ring(2)]
    for _ in range((order - 1) // 2):
        next_row = [ring(0) for _ in range(len(coefficients) + 1)]
        for k, c in enumerate(coefficients):
            if c.is_zero():
                continue
            tc = (t * c) % relation
            if k:
                next_row[k - 1] += (2 * k * (2 * k + 1)) * tc
            next_row[k] -= (4 * (k + 1)**2) * (c + tc)
            next_row[k + 1] += (2 * (2 * k + 3) * (k + 2)) * c
        while len(next_row) > 1 and next_row[-1].is_zero():
            next_row.pop()
        coefficients = next_row
    return ring, coefficients


def value_gcd(n, ring, coefficients, u):
    value = ring(0)
    for c in reversed(coefficients):
        value = value * u + c
    return gcd(n, *(int(c) for c in value))


def check():
    # At 7 the Legendre Hasse polynomial survives in this ring but its square vanishes.
    field, relation = legendre_cm_algebra(7, -4)
    hasse = field([comb(3, i)**2 for i in range(4)]) % relation
    assert not hasse.is_zero() and (hasse**2 % relation).is_zero()
    # The derivative and gcd use only N, the public discriminant, and u.
    # The scoring loop uses known primes to exhaust all distinct ordinary coordinates.
    for n, discriminant, inert, ordinary in (
        (35, -4, 7, 5), (65, -3, 5, 13), (119, -15, 7, 17),
        (5**2 * 7, -4, 7, 5), (5 * 7 * 13, -4, 7, 5),
    ):
        ring, coefficients = derivative_polynomial(n, discriminant)
        divisors = [value_gcd(n, ring, coefficients, u) for u in range(ordinary)]
        assert all(d % inert == 0 for d in divisors)
        misses_ordinary = sum(d % ordinary != 0 for d in divisors)
        assert 2 * misses_ordinary > ordinary
        print(f"N={n}, D={discriminant}, missing ordinary prime at {misses_ordinary}/{ordinary} coordinates")


if __name__ == "__main__":
    check()
