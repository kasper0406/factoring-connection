"""Exact diagnostics for the expected cost of launching a KeyBreak descent."""
from collections import Counter
from fractions import Fraction
from math import comb, factorial, gcd, isqrt, prod


def prime_divisors(value):
    result = []
    for candidate in range(2, isqrt(value) + 1):
        if value % candidate == 0:
            result.append(candidate)
            while value % candidate == 0:
                value //= candidate
    if value > 1:
        result.append(value)
    return result


def squarefree_shape(value, band, max_count):
    if value == 0:
        return False
    primes = prime_divisors(value)
    return len(primes) <= max_count and set(primes) <= band and prod(primes) == value


def check_shape_count(modulus, band, max_count):
    limit = isqrt(2 * modulus) + 1
    allowed = {x for x in range(1, limit + 1) if squarefree_shape(x, band, max_count)}
    roots = Counter(h*h % modulus for h in range(1, modulus) if gcd(h, modulus) == 1)
    multiplicity = 2**len(prime_divisors(modulus))
    assert all(count == multiplicity for count in roots.values())
    # Count a superset of canonical outputs, directly by public ratios.
    ratios = {
        sign * a * pow(b, -1, modulus) % modulus
        for a in allowed for b in allowed if gcd(b, modulus) == 1 for sign in (-1, 1)
    }
    ratio_root_count = sum(roots[r] for r in ratios)
    # Independently choose a shortest vector for each actual public residue.
    # A shortest nonzero vector has length at most sqrt(2N); horizontal
    # nonzero vectors have length at least N. Both signs give the same shape.
    accepted = 0
    for r, count in roots.items():
        def shortest_for_denominator(b):
            a = r * b % modulus
            a = min(a, modulus - a)
            return a*a + b*b, a, b
        _, a, b = min(shortest_for_denominator(b) for b in range(1, limit + 1))
        if gcd(a, b) == gcd(a*b, modulus) == 1 and a in allowed and b in allowed:
            accepted += count
    assert 0 < accepted <= ratio_root_count <= 2 * len(allowed)**2 * multiplicity
    return accepted, ratio_root_count, multiplicity


def check_moment():
    for x, interval in [(200, {2, 3, 5, 7}), (1500, {5, 7, 11, 13, 17})]:
        for t in (1, 2, 3):
            observed = sum(comb(sum(m % p == 0 for p in interval), t) for m in range(1, x+1))
            reciprocal_sum = sum(Fraction(1, p) for p in interval)
            assert observed <= x * reciprocal_sum**t / factorial(t)


def check_cost():
    f = Fraction
    density = f(9, 20)
    search = f(7, 5) - density
    raw = f(237, 80) - density
    algebraic_count = f(62, 25) - density
    assert search == f(19, 20) and raw == f(201, 80)
    assert f(76313, 322500) < (f('2.517') - algebraic_count)**2
    assert f(4489, 2250) < (f('2.813') - f(7, 5))**2
    assert 3 * search == f(57, 20)
    # log2(7) < 20/7 and log2(3) < 8/5 by exact exponentiation.
    assert 7**7 < 2**20 and 3**5 < 2**8
    improved_h0_squared = f(200, 201)**2 * f(4489, 2250)
    assert improved_h0_squared == f(160, 81)
    lower, upper = f('2.8054567'), f('2.8054568')
    assert (lower - f(7, 5))**2 < improved_h0_squared < (upper - f(7, 5))**2
    assert max(raw, f('2.517'), f(49, 20), search*f(20, 7),
               search*(1+f(8, 5)), search*2) < lower


if __name__ == '__main__':
    check_moment()
    check_cost()
    for modulus in (77, 315, 385, 5005, 10403, 15015):
        values = check_shape_count(modulus, {2, 3, 5, 7, 11, 13, 17, 19}, 3)
        print(f"N={modulus}: shortest-vector hits, ratio superset, roots per square = {values}")
    print("Moment and cost checks passed; improved c is between 2.8054567 and 2.8054568.")
