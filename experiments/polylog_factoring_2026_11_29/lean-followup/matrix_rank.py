"""Multiplication by f(X^N) modulo a public random f. Requires python-flint."""
from collections import Counter
from itertools import combinations, product
from math import gcd
from random import Random

from flint import fmpz, fmpz_mat, fmpz_mod_poly_ctx, fmpz_poly


def operator(modulus, coefficients):
    ring = fmpz_mod_poly_ctx(modulus)
    f = ring(coefficients)
    x = ring.gen()
    image = f.compose_mod(x.pow_mod(modulus, f), f)
    columns = []
    for _ in range(f.degree()):
        columns.append([int(image[i]) for i in range(f.degree())])
        image = (x * image) % f
    return fmpz_mat([list(row) for row in zip(*columns)])


def rank_factor(modulus, matrix):
    smith = matrix.snf()
    for i in range(smith.ncols()):
        divisor = gcd(int(smith[i, i]), modulus)
        if 1 < divisor < modulus:
            return divisor
    return None


def local_nullity(prime, exponent, coefficients):
    ring = fmpz_mod_poly_ctx(prime)
    f = ring(coefficients)
    y = ring.gen().pow_mod(exponent, f)
    return f.gcd(f.compose_mod(y, f)).degree()


def jacobi_disc(modulus, coefficients):
    # A monic polynomial has integral discriminant, so calculate it over Z.
    f = fmpz_poly(coefficients)
    d = f.degree()
    discriminant = (-1) ** (d*(d-1)//2) * f.resultant(f.derivative())
    return discriminant.jacobi(modulus)


def check_public(modulus, p, q, coefficients):
    a = local_nullity(p, modulus, coefficients)
    b = local_nullity(q, modulus, coefficients)
    # Frobenius preserves the root set, and it can raise multiplicities.
    for s, partner, nullity in ((p, q, a), (q, p, b)):
        partner_nullity = local_nullity(s, partner, coefficients)
        assert bool(nullity) == bool(partner_nullity)
        if jacobi_disc(s, coefficients):
            assert nullity == partner_nullity
    factor = rank_factor(modulus, operator(modulus, coefficients))
    assert (factor is not None) == (a != b)
    return a, b, factor


def check():
    exact = Counter()
    n = 35
    for a, b in product(range(n), repeat=2):
        f = [a, b, 1]
        rp, rq, factor = check_public(n, 5, 7, f)
        if jacobi_disc(n, f) == -1:
            exact['accepted'] += 1
            exact['split'] += factor is not None
    print('35, all monic quadratics:', dict(exact))
    example = [16, 4, 1]
    assert jacobi_disc(n, example) == -1 and gcd(n, int(operator(n, example).det())) == n
    assert check_public(n, 5, 7, example) == (2, 1, 5)
    assert exact['accepted'] == (5-1)*5*(7-1)*7//2

    for bound in (128, 1024, 8192):
        rng = Random(20261130 + bound)
        primes = [s for s in range(bound, 2*bound) if fmpz(s).is_prime()]
        pairs = list(combinations(primes, 2))
        counts = Counter()
        for _ in range(1800):
            p, q = rng.choice(pairs)
            n = p*q
            d = rng.choice((2, 4, 8))
            f = [rng.randrange(n) for _ in range(d)] + [1]
            if jacobi_disc(n, f) != -1:
                continue
            counts['accepted'] += 1
            rp, rq, factor = check_public(n, p, q, f)
            counts['split'] += factor is not None
            counts['both_full'] += (rp == rq == 0)
            if all(gcd(c, n) == 1 for c in f):
                counts['unit_inputs'] += 1
                counts['unit_splits'] += factor is not None
        print(f'B={bound}, 1800 proposals:', dict(counts))


def check_projection():
    # d=2, k=1. Enumerate both random vectors for each possible input rank.
    for s in (3, 5, 7):
        vectors = list(product(range(s), repeat=2))
        for rank in range(3):
            successes = sum(sum(a[i]*b[i] for i in range(rank)) % s != 0
                            for a in vectors for b in vectors)
            assert successes * s**(rank+1) == len(vectors)**2 * (s**rank-1) * (s-1)
    print('Verified independent-projection law in all 9 small cases.')


if __name__ == '__main__':
    check()
    check_projection()
