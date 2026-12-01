"""Encode positive Subset Sum at the existing moment decoder's first location."""
from math import prod
from random import SystemRandom

from flint import fmpz

from reciprocal_theta import PaddedMoment


def _prime_in_dyadic_band(low, rng):
    while True:
        p = rng.randrange(low, 2*low) | 1
        if fmpz(p).is_prime():
            return p


def _core(weights, length, denominator, primes):
    product = prod(primes)
    residue = 0
    for weight, prime in zip(weights, primes):
        scale = 4*denominator*length
        coefficient = (prime*weight*(4*denominator-1)+scale-1)//scale
        complement = product//prime
        local = pow(coefficient*complement, -1, prime)
        residue += local*complement*pow(complement, -1, prime)
    return product, residue % product, primes


def first_query_instance(weights, target, extra_bits=0, rng=None):
    """Return pad, center, prime factors of n, length L and separation E."""
    if (not weights or min(weights) < 1 or not 0 <= target <= sum(weights)
            or extra_bits < 0):
        raise ValueError("expected positive weights, in-range target and nonnegative extra bits")
    rng = SystemRandom() if rng is None else rng
    marker = 3*sum(weights)+1
    marked = [*weights, marker]
    m = len(marked)
    length = 4*(target+marker)
    roots = 1 << (m+1)
    separation = 1024*roots*(1 << extra_bits)
    denominator = separation*length
    minimum = 8192*m*roots*denominator
    primes = [_prime_in_dyadic_band(minimum << i, rng) for i in range(2*m)]
    cores = [_core(marked, length, denominator, primes[i:i+m]) for i in (0,m)]
    max_core = max(core[0] for core in cores)
    # Try a compact band first. Larger stages cover the unconditional prime theorem.
    h = 2*max_core.bit_length()+denominator.bit_length()+12
    while True:
        H = 1 << h
        progressions = []
        for product, residue, factors in cores:
            scale = product*denominator
            first = ((H*(denominator+4)-residue*scale)//(scale*product))+1
            last = (H*(denominator+6)-residue*scale)//(scale*product)
            progressions.append((product, residue, factors, first, last))
        for _ in range(h*h):
            product, residue, factors, first, last = rng.choice(progressions)
            if first <= last:
                p = residue+product*rng.randint(first, last)
                if fmpz(p).is_prime():
                    return PaddedMoment(product*p), H//2, [*factors, p], length, separation
        h *= 2


def high_moment_threshold(modulus, length, order):
    """A coarse log reading above this integer decides the YES side."""
    scale = (modulus//length).bit_length()-1
    return -2*order*scale
