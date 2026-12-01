"""Exact reductions for the parity of a half-system of modular squares.

The oracle argument monic(n, limit) returns the parity of the number of
1 <= x <= (n-1)/2 with 1 <= (x*x % n) <= limit. Reference evaluators are
identified separately and are not polynomial-time general factoring routines.
"""

from math import gcd
from random import SystemRandom


def monic_scan(n, limit):
    """Unfactored linear-time reference, updating x^2 by first differences."""
    value = parity = 0
    for x in range(1, (n + 1) // 2):
        value = (value + 2 * x - 1) % n
        parity ^= 0 < value <= limit
    return parity


def split_monic(n, monic, rng=None):
    """Las Vegas oracle split for odd n with at least two distinct prime divisors."""
    rng = SystemRandom() if rng is None else rng
    while True:
        hi = rng.randrange(n)
        if monic(n, hi):
            break
    lo = 0
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if monic(n, mid):
            hi = mid
        else:
            lo = mid
    divisor = gcd(hi, n)
    if not 1 < divisor < n:
        raise ArithmeticError("parity oracle failed the verified divisor test")
    return divisor


def factor_with_monic(n, monic, rng=None):
    """Complete factorization using exact primality, integer roots and the oracle."""
    from collections import Counter
    from flint import fmpz
    from sympy import integer_nthroot, primerange

    if n < 1:
        raise ValueError("expected a positive integer")
    factors = Counter()
    while n % 2 == 0:
        factors[2] += 1
        n //= 2
    pending = [(n, 1)]
    while pending:
        value, multiplicity = pending.pop()
        if value == 1:
            continue
        if fmpz(value).is_prime():
            factors[value] += multiplicity
            continue
        for exponent in primerange(2, value.bit_length() + 1):
            root, exact = integer_nthroot(value, exponent)
            if exact:
                pending.append((int(root), exponent * multiplicity))
                break
        else:
            divisor = split_monic(value, monic, rng)
            pending.extend(((divisor, multiplicity), (value // divisor, multiplicity)))
    return dict(sorted(factors.items()))


def scaled_from_monic(n, coefficient, limit, monic):
    """Reduce a scaled prefix to monic prefixes by coprime padding and reciprocity."""
    if not 0 <= limit < n:
        raise ValueError("expected a canonical cutoff")
    return scaled_fraction_from_monic(n, coefficient, limit, n, monic)


def scaled_fraction_from_monic(n, coefficient, numerator, denominator, monic):
    """Keep the rational cutoff's denominator throughout coprime padding."""
    if n < 3 or n % 2 == 0 or gcd(n, coefficient) != 1:
        raise ValueError("expected an odd modulus and a unit")
    if not 0 <= numerator < denominator:
        raise ValueError("expected a rational cutoff in [0,1)")
    result = 0
    strict = False
    while True:
        limit = (n * numerator - int(strict)) // denominator
        if limit <= 0:
            return result
        c = coefficient % n
        if 2 * c > n:
            c -= n
        while c % 4 == 0:
            c //= 4
        if c % 2 == 0:
            candidate = c + 2 * n
            if candidate % 8 != 4:
                candidate = c - 2 * n
            c = candidate // 4
        if c < 0:
            result ^= monic(n, n - 1)
            numerator = denominator - numerator
            strict = not strict
            limit = n - 1 - limit
            c = -c
        if c == 1:
            return result ^ monic(n, limit)
        padded = n * c
        cutoff = (padded * numerator - int(strict)) // denominator
        result ^= monic(padded, cutoff)
        n, coefficient = c, n


def contrast_from_factors(n, factors, coefficient, limit):
    """Polynomial-bit reverse reduction, using the supplied prime factorization."""
    if gcd(n, coefficient) != 1:
        raise ValueError("expected a unit multiplier")
    parity = 0
    for p, e in factors:
        if pow(coefficient % p, (p - 1) // 2, p) == p - 1:
            power = 1
            for _ in range(e):
                power *= p
                parity ^= (limit // (n // power)) & 1
    return parity


def dyadic_word(n, coefficient, contrast):
    """Read the XOR of the selected local prime-power words at dyadic cutoffs."""
    from sympy import jacobi_symbol

    symbol = int(jacobi_symbol(coefficient, n))
    if not symbol:
        raise ValueError("expected a unit multiplier")
    word = int(symbol < 0)
    for bit in range(1, n.bit_length()):
        word |= contrast(n, coefficient, n >> bit) << bit
    return word


def prime_from_small_denominators(n, coefficient, contrast=None, *, monic=None):
    """Recover the selected prime of a semiprime at small rational cutoffs."""
    from sympy import jacobi_symbol, primerange

    if jacobi_symbol(coefficient, n) != -1:
        raise ValueError("expected a multiplier with Jacobi symbol -1")
    if (contrast is None) == (monic is None):
        raise ValueError("supply exactly one of contrast or monic")
    bound = 2 * n.bit_length() + 2
    combined, modulus = 0, 1
    for prime in primerange(2, bound + 1):
        denominator = prime
        while denominator * prime <= bound:
            denominator *= prime
        digits = (denominator - 1).bit_length()
        fraction_bits = 0
        for bit in range(1, digits + 1):
            whole, numerator = divmod(1 << bit, denominator)
            limit = numerator * n // denominator
            value = 0
            if numerator:
                if monic is None:
                    value = contrast(n, coefficient, limit)
                else:
                    value = monic(n, limit) ^ scaled_fraction_from_monic(
                        n, coefficient, numerator, denominator, monic
                    )
            fraction_bits = 2 * fraction_bits + (value ^ (whole & 1))
        residue = -(-(denominator * fraction_bits) // (1 << digits))
        adjustment = (residue - combined) * pow(modulus, -1, denominator) % denominator
        combined += adjustment * modulus
        modulus *= denominator
        if modulus > n:
            if 1 < combined < n and n % combined == 0:
                return combined
            raise ArithmeticError("small-denominator oracle failed the divisor test")
    raise ArithmeticError("insufficient CRT modulus")


def split_normalized(n, contrast, rng=None):
    """Oracle split with dyadic initial queries and ordinary prefix bisection."""
    rng = SystemRandom() if rng is None else rng
    while True:
        coefficient = rng.randrange(1, n)
        g = gcd(coefficient, n)
        if g != 1:
            return g
        word = dyadic_word(n, coefficient, contrast)
        direct = gcd(word, n)
        if 1 < direct < n:
            return direct
        if word >> 1:
            hi = n >> (word.bit_length() - 1)
            break
    lo = 0
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if contrast(n, coefficient, mid):
            hi = mid
        else:
            lo = mid
    divisor = gcd(n, hi)
    if not 1 < divisor < n:
        raise ArithmeticError("contrast oracle failed the verified divisor test")
    return divisor
