"""Exact diagnostics for the smooth-ratio substitution. Run with Python 3."""
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt, prod


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def valid_half(n, factors, cutoff, count, excluded_product):
    """Verify the reported primes with multiplicity encoded by repetition."""
    return (
        len(factors) == count
        and len(set(factors)) == count
        and all(cutoff < 2 * p and p <= cutoff and prime(p) for p in factors)
        and prod(factors) == n
        and gcd(n, excluded_product) == 1
    )


def valid_pair(x, y, left, right, cutoff, count, excluded_product):
    return (
        valid_half(x, left, cutoff, count, excluded_product)
        and valid_half(y, right, cutoff, count, excluded_product)
        and gcd(x, y) == 1
    )


def diagnostic_small_factors(n, cutoff):
    factors = []
    for p in range(2, cutoff + 1):
        if prime(p):
            while n % p == 0:
                factors.append(p)
                n //= p
    return factors


def check_certificates():
    cutoff = 11
    entries = range(2, 141)
    lists = {x: diagnostic_small_factors(x, cutoff) for x in entries}
    checks = 0
    for count, excluded_product in product((1, 2), (1, 7)):
        band = [p for p in (7, 11) if excluded_product % p]
        subsets = list(combinations(band, count))
        expected = {
            (prod(a), prod(b)) for a in subsets for b in subsets if set(a).isdisjoint(b)
        }
        for x, y in product(entries, repeat=2):
            assert valid_pair(x, y, lists[x], lists[y], cutoff, count, excluded_product) == (
                (x, y) in expected
            )
            checks += 1
    x, y = 17 * 19, 23 * 29
    assert valid_pair(x, y, [19, 17], [23, 29], 31, 2, 1)
    assert not valid_pair(x, y, [17], [23, 29], 31, 2, 1)
    assert not valid_pair(x, y, [17, 19], [23, 29], 31, 2, 17)
    assert not valid_pair(x, 19 * 23, [17, 19], [19, 23], 31, 2, 1)
    assert not valid_half(17**2, [17, 17], 31, 2, 1)
    assert not valid_half(21 * 23, [21, 23], 31, 2, 1)
    assert not valid_half(13 * 31, [13, 31], 31, 2, 1)
    return checks


def check_costs():
    f = Fraction
    q_coefficient_squared = 4 * f(2, 3) * f(1, 3)
    assert q_coefficient_squared < f(95, 100) ** 2
    top_cost = f('21.15') + f('.95')
    assert top_cost == f('22.10')
    recursion_discount_upper = f('.465')
    assert recursion_discount_upper**3 > f(1, 10)
    for target, matrix_exponent in [(55, 3), (44, f('2.38'))]:
        recursion = f('23.30') + target * recursion_discount_upper
        matrix = f('18.1') * matrix_exponent
        assert max(top_cost, recursion, matrix, 38, f('23.30') + f('18.1')) < target
        print(f"C={target}: matrix {matrix}, recursive cost < {recursion}")
    h1_squared = f(76313, 322500)
    updated_h1_squared = f(200, 201)**2 * h1_squared
    assert updated_h1_squared == f(272, 1161)
    test_count = f(62, 25)
    assert (f('2.96644') - test_count)**2 < h1_squared < (f('2.96645') - test_count)**2
    assert (f('2.9640256') - test_count)**2 < updated_h1_squared < (f('2.9640257') - test_count)**2
    assert (f(237, 80) - test_count)**2 < updated_h1_squared
    updated_h0_squared = f(200, 201)**2 * f(4489, 2250)
    assert updated_h0_squared < (f('2.9') - f(7, 5))**2
    print("KeyBreak with bounded recognition: 2.9640256 < coefficient < 2.9640257")
    for cap in [1, 2, 3, 16, 200, 1000, 10**100]:
        repetitions = (200 * cap - 1).bit_length()
        assert f(2 * cap, 2**repetitions) <= f(1, 100)


def check_slope_classes():
    def classes(A, H, M):
        hits = {}
        for a, b in product(range(-A, A + 1), range(1, H + 1)):
            if gcd(a, b) == 1 and gcd(b, M) == 1:
                hits.setdefault(a * pow(b, -1, M) % M, []).append((a, b))
        return hits
    assert max(map(len, classes(12, 8, 5 * 7 * 11).values())) == 1
    assert {(1, 1), (-3, 2)} <= set(classes(3, 3, 5)[1])


if __name__ == '__main__':
    print(f"{check_certificates()} exhaustive small certificate comparisons passed")
    check_costs()
    check_slope_classes()
    print("Amplification and slope-class checks passed")
