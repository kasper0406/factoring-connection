"""Read a unitary divisor from modular-square parity at small fractions.

The compiler needs only the auxiliary prime. The oracle takes a unit scale
and a rational cutoff on the original odd modulus and returns normalized parity.
"""

from dataclasses import dataclass
from functools import lru_cache
from math import gcd, isqrt
from random import SystemRandom

import numpy as np
from sympy import jacobi_symbol


@dataclass(frozen=True)
class BucketPlan:
    prime: int
    anchor: int
    # Masks over the rational queries followed by the public Jacobi bit.
    cuts: tuple
    selectors: tuple
    rank: int


def _is_auxiliary_prime(value):
    # The numerical size of an auxiliary prime is polynomial in the input bit length.
    return value == 2 or (
        value > 2
        and value % 2 == 1
        and all(value % divisor for divisor in range(3, isqrt(value) + 1, 2))
    )


def _next_order(previous):
    candidate = 3 if previous < 3 else previous + 4
    while not _is_auxiliary_prime(candidate):
        candidate += 4
    return candidate


def _reduce(mask, combination, basis):
    while mask:
        pivot = mask.bit_length() - 1
        if pivot not in basis:
            break
        row, source = basis[pivot]
        mask ^= row
        combination ^= source
    return mask, combination


def compile_anchor(prime, anchor):
    """Compile exact binary readouts, or return None for an insufficient anchor."""
    if prime < 3 or prime % 4 != 3 or not _is_auxiliary_prime(prime):
        raise ValueError("expected a prime congruent to 3 modulo 4")
    if anchor < 1 or anchor & (anchor - 1):
        raise ValueError("expected a power of two")
    modulus = prime * anchor
    units = [u for u in range(1, modulus) if gcd(u, modulus) == 1]
    # Opposite nonboundary angles have complementary readings for every unit.
    # The public total supplies the missing half, including the half-turn itself.
    cuts = tuple(range(2, modulus, 2))
    small_entries = modulus.bit_length() * 2 < 63
    if small_entries:
        unit_array = np.asarray(units, dtype=np.int64)
    total = 1 << len(cuts)
    basis = {}
    all_units = (1 << len(units)) - 1
    basis[len(units) - 1] = (all_units, total)
    for index, numerator in enumerate(cuts):
        s = numerator // 2
        source = 1 << index
        if small_entries:
            indicators = 2 * ((s * unit_array) % modulus) >= modulus
            mask = int.from_bytes(
                np.packbits(indicators, bitorder="little").tobytes(), "little"
            )
        else:
            mask = sum(
                1 << i for i, u in enumerate(units) if 2 * (s * u % modulus) >= modulus
            )
        mask, source = _reduce(mask, source, basis)
        if mask:
            basis[mask.bit_length() - 1] = (mask, source)

    buckets = {}
    for i, u in enumerate(units):
        z = u * u % prime
        buckets[z] = buckets.get(z, 0) | (1 << i)
    selectors = []
    for z, mask in sorted(buckets.items()):
        remainder, source = _reduce(mask, 0, basis)
        if remainder:
            return None
        selectors.append((z, source))
    return BucketPlan(prime, anchor, cuts, tuple(selectors), len(basis))


@lru_cache(maxsize=512)
def compile_prime(prime):
    anchor = 1
    while anchor <= 4 * prime:
        plan = compile_anchor(prime, anchor)
        if plan is not None:
            return plan
        anchor *= 2
    raise ArithmeticError("the proved anchor bound failed")


def bucket_support(n, coefficient, plan, contrast, symbol=None):
    """Return squared residues with an odd number of active prime powers."""
    if symbol is None:
        symbol = int(jacobi_symbol(coefficient, n))
    if not symbol or n % plan.prime == 0:
        raise ValueError("the scale and the auxiliary prime must be units")
    modulus = plan.prime * plan.anchor
    needed = 0
    for _, mask in plan.selectors:
        needed |= mask
    bits = int(symbol < 0) << len(plan.cuts)
    for index, numerator in enumerate(plan.cuts):
        if (needed >> index) & 1:
            value = contrast(n, coefficient, numerator, modulus)
            if value not in (0, 1):
                raise ValueError("expected a parity bit")
            bits |= int(value) << index
    return tuple(z for z, mask in plan.selectors if (mask & bits).bit_count() % 2)


def _combine(value, modulus, residue, prime):
    adjustment = (residue - value) * pow(modulus, -1, prime) % prime
    return value + modulus * adjustment, modulus * prime


def reconstruct(n, coefficient, contrast, *, early_split=False):
    """Return the exact selected prime-power product's gcd, or a verified early split.

    The exact result is the product of p**e dividing n for which (coefficient/p)=-1.
    Auxiliary primes dividing n are skipped in exact mode, or returned in split mode.
    """
    if n <= 1 or n % 2 == 0 or gcd(n, coefficient) != 1:
        raise ValueError("expected an odd input and a unit scale")
    symbol = int(jacobi_symbol(coefficient, n))
    b = n.bit_length()
    height_bits = b * (b + 1)
    # The colliding primes divide the product of pairwise differences of u**2.
    # Its bit logarithm is bounded by (b-1)*height_bits.
    budget = (b - 1) * height_bits + height_bits + 1
    degree = -1
    value, modulus, used = 0, 1, 1
    prime = 2
    while used.bit_length() <= budget:
        prime = _next_order(prime)
        if n % prime == 0:
            if early_split and prime < n:
                return prime
            continue
        support = bucket_support(n, coefficient, compile_prime(prime), contrast, symbol)
        used *= prime
        if len(support) < degree:
            continue
        if len(support) > degree:
            degree = len(support)
            value, modulus = 0, 1
        product = 1
        for residue in support:
            product = product * residue % prime
        value, modulus = _combine(value, modulus, product, prime)
        if early_split:
            factor = gcd(value, n)
            if 1 < factor < n:
                return factor
    if modulus.bit_length() <= height_bits:
        raise ArithmeticError("insufficient collision-free CRT modulus")
    return gcd(value, n)


def split_with_rational_cuts(n, contrast, rng=None):
    """Las Vegas split for odd n with at least two distinct prime factors."""
    rng = SystemRandom() if rng is None else rng
    while True:
        coefficient = rng.randrange(1, n)
        factor = gcd(coefficient, n)
        if factor == 1:
            factor = reconstruct(n, coefficient, contrast, early_split=True)
        if 1 < factor < n and n % factor == 0:
            return factor


def integer_roots_from_lists(n, blocks, *, bound, degree, list_limit, minimum_bits):
    """LLL integer candidates from CRT residue lists under caller-proved size bounds."""
    from flint import fmpz_mat, fmpz_poly
    from math import prod

    modulus = 1
    lifts = []
    lengths = []
    for ell, support in blocks:
        if not _is_auxiliary_prime(ell) or modulus % ell == 0 or n % ell == 0:
            raise ValueError("expected distinct auxiliary primes coprime to the input")
        residues = tuple(sorted(set(support)))
        if len(residues) > list_limit or any(not 0 <= r < ell for r in residues):
            raise ValueError("invalid residue list")
        lengths.append((ell, len(residues)))
        while len(lifts) < len(residues):
            lifts.append(0)
        for j, previous in enumerate(lifts):
            residue = residues[j] if j < len(residues) else 0
            lifts[j], _ = _combine(previous, modulus, residue, ell)
        modulus *= ell
    if modulus.bit_length() <= minimum_bits:
        raise ValueError("insufficient aggregate modulus for the proved bound")
    # At position j the global lift reduces to the j-th local root wherever
    # that position exists. Later factors may be zero-padding in short lists.
    powers = [bound ** j for j in range(degree + 1)]
    polynomial = [1]
    rows = []
    for j in range(degree + 1):
        leading = prod(ell for ell, size in lengths if size > j)
        row = []
        for k, entry in enumerate(polynomial[:-1]):
            coefficient_value = leading * entry % modulus
            if 2 * coefficient_value > modulus:
                coefficient_value -= modulus
            row.append(coefficient_value * powers[k])
        rows.append(row + [leading * powers[j]] + [0] * (degree - j))
        root = lifts[j] if j < len(lifts) else 0
        polynomial = [
            ((polynomial[k - 1] if k else 0) - root * (polynomial[k] if k <= j else 0))
            % modulus
            for k in range(j + 2)
        ]
    vector = fmpz_mat(rows).lll().tolist()[0]
    poly = fmpz_poly([int(v) // power for v, power in zip(vector, powers)])
    return tuple(int(root) for root, _ in poly.roots())


def selected_factors_from_lists(n, coefficient, blocks):
    """Recover all selected primes and their exact exponents from the residue lists.

    The proof uses distinct auxiliary primes coprime to n, at least 32*b*b bits
    of prime product, list sizes at most b, and at most a quarter of that
    logarithmic weight in arbitrarily changed blocks.
    """
    from flint import fmpz

    if n <= 1 or n % 2 == 0 or gcd(n, coefficient) != 1:
        raise ValueError("expected an odd input and a unit scale")
    b = n.bit_length()
    candidates = integer_roots_from_lists(n, blocks, bound=n*n, degree=8*b,
                                         list_limit=b, minimum_bits=32*b*b)
    factors = {}
    for value in candidates:
        if value <= 1:
            continue
        prime = isqrt(value)
        if (
            prime * prime != value
            or n % prime
            or not fmpz(prime).is_prime()
            or jacobi_symbol(coefficient, prime) != -1
        ):
            continue
        remaining = n
        exponent = 0
        while remaining % prime == 0:
            exponent += 1
            remaining //= prime
        factors[prime] = exponent
    return factors


def selected_factors_short(n, coefficient, contrast):
    """All selected prime factors with O(bit_length(n)**4) cutoff denominators."""
    if n <= 1 or n % 2 == 0 or gcd(n, coefficient) != 1:
        raise ValueError("expected an odd input and a unit scale")
    b = n.bit_length()
    symbol = int(jacobi_symbol(coefficient, n))
    blocks = []
    modulus = 1
    ell = 2
    while modulus.bit_length() <= 32 * b * b:
        ell = _next_order(ell)
        if n % ell == 0:
            continue
        support = bucket_support(n, coefficient, compile_prime(ell), contrast, symbol)
        blocks.append((ell, support if len(support) <= b else ()))
        modulus *= ell
    return selected_factors_from_lists(n, coefficient, blocks)


def factor_all_rational(n, contrast, rng=None):
    """Las Vegas complete factorization with each batch on the original odd part."""
    from math import prod

    if n < 1:
        raise ValueError("expected a positive integer")
    rng = SystemRandom() if rng is None else rng
    odd = n
    exponent = 0
    while odd % 2 == 0:
        odd //= 2
        exponent += 1
    factors = {2: exponent} if exponent else {}
    if odd == 1:
        return factors
    batch = (2 * odd.bit_length() - 1).bit_length()
    while True:
        scales = []
        while len(scales) < batch:
            scale = rng.randrange(1, odd)
            if gcd(scale, odd) == 1:
                scales.append(scale)
        for scale in scales:
            factors.update(selected_factors_short(odd, scale, contrast))
        if prod(p**e for p, e in factors.items()) == n:
            return dict(sorted(factors.items()))
