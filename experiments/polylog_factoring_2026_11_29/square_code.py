"""Individual square-code coordinates, oracle reductions, and native folded theta jets."""

from fractions import Fraction
from math import comb, gcd
from random import SystemRandom

from flint import fmpz
from sympy import integer_nthroot, jacobi_symbol, primerange


def prime_power(value):
    """Return (prime, exponent) for a prime power, or None."""
    if value < 2:
        return None
    exponent = 1
    base = value
    for ell in primerange(2, value.bit_length() + 1):
        while True:
            root, exact = integer_nthroot(base, ell)
            if not exact:
                break
            base = int(root)
            exponent *= ell
    return (base, exponent) if fmpz(base).is_prime() else None


def coordinate(n, c, r):
    """Coefficient of the normalized square histogram in F_2[X]/(X^n-1)."""
    r %= n
    if r == 0:
        return 0
    active = prime_power(n // gcd(n, r))
    if active is None:
        return 0
    p, t = active
    e = 0
    rest = n
    while rest % p == 0:
        e += 1
        rest //= p
    return int((e-t) % 2 == 0 and jacobi_symbol(c, p) == -1)


def frequency(n, c, k):
    """Binary spectrum at index k relative to a primitive n-th root."""
    return int(jacobi_symbol(c, n // gcd(n, k)) == -1)


def rank_from_factors(n, c, factors):
    """Reference rank oracle using a disclosed prime factorization."""
    bias = 1
    for p, e in factors.items():
        power = p**e
        if jacobi_symbol(c, p) == 1:
            bias *= power
        else:
            bias *= (2 + (p - 1)*(-p)**e) // (p + 1)
    return (n - bias) // 2


def _weight(p, e):
    power = p**e
    return Fraction(abs(2 + (p-1)*(-p)**e), (p+1)*power)


def factor_from_ranks(n, rank, rng=None):
    """Complete odd factorization. All rank queries use the original n."""
    if n <= 1 or n % 2 == 0:
        raise ValueError("expected an odd modulus greater than one")
    rng = SystemRandom() if rng is None else rng
    remaining = n
    found = {}
    while remaining > 1:
        last = prime_power(remaining)
        if last is not None:
            p, e = last
            found[p] = e
            break
        bits = remaining.bit_length()
        dimension = (2 * bits - 1).bit_length()
        multipliers = [1]
        for _ in range(dimension):
            c = rng.randrange(1, n)
            while gcd(c, n) != 1:
                c = rng.randrange(1, n)
            multipliers += [a*c % n for a in multipliers]
        transform = []
        for c in multipliers:
            value = Fraction(abs(n - 2*rank(n, c)), n) if c != 1 else Fraction(1)
            for p, e in found.items():
                if jacobi_symbol(c, p) == -1:
                    value /= _weight(p, e)
            transform.append(value)
        # Multiplicative Walsh transform. Signs of the exponents are +,-.
        step = 1
        while step < len(transform):
            for first in range(0, len(transform), 2*step):
                for i in range(first, first+step):
                    x, y = transform[i], transform[i+step]
                    transform[i], transform[i+step] = x*y, x/y
            step *= 2
        for value in transform[1:]:
            # For a singleton, this numerator is p^(e*2^(dimension-1)).
            divisor = gcd(remaining, value.numerator)
            candidate = prime_power(divisor)
            if candidate is None:
                continue
            p = candidate[0]
            e = 0
            while remaining % p == 0:
                e += 1
                remaining //= p
            found[p] = e
    return dict(sorted(found.items()))


def folded_jet(n, c, length):
    """Factor-or-evaluate K_c(-1+t) mod (n,t^length) for odd n,c.

    Returns (proper divisor, None) if a small denominator shares a factor
    with n, otherwise (None, coefficients). Requires length < n.
    """
    if n <= 1 or n % 2 == 0 or c < 1 or c % 2 == 0 or not 1 <= length < n:
        raise ValueError("expected odd n,c and 1 <= length < n")
    for j in range(2, length + 1):
        divisor = gcd(j, n)
        if divisor > 1:
            return divisor, None
    half = (n + 1) // 2
    # Euler polynomial values at zero from (exp(z)+1) * E(z) = 2.
    euler = [1]
    for k in range(1, 2*length):
        euler.append(-half * sum(comb(k, j)*v for j, v in enumerate(euler)) % n)
    inverse = [0] + [pow(j, -1, n) for j in range(1, length+1)]
    logarithm = [0] + [-inverse[j] % n for j in range(1, length)]
    answer = [0]*length
    scale = -c % n
    coefficients = []
    for h in range(length):
        coefficients.append(scale * euler[2*h+1] % n)
        scale = scale * c * inverse[h+1] % n
    # Horner composition with the truncated logarithm.
    for coeff in reversed(coefficients):
        answer = [coeff] + [sum(answer[i-j]*logarithm[j] for j in range(1, i+1)) % n
                            for i in range(1, length)]
    return None, answer
