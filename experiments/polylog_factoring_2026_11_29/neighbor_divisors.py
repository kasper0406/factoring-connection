"""Dyadic divisor counts conditional on the divisibility data of nearby integers."""
from math import gcd, prod

from flint import arb, ctx
from sympy import primerange


def local_overlap(p, exponent, radius, two_sided):
    """Ratio of conditional pair probability to the independent baseline."""
    if exponent == 0:
        return 1, 1
    known_power = 1
    for _ in range(exponent):
        if known_power*p > radius:
            break
        known_power *= p
    else:
        return known_power, 1
    missing_digits = p-min(p-1, (2 if two_sided else 1)*(radius//known_power))
    return known_power*p, missing_digits


def moment_table(x, radius, two_sided=True):
    """Evaluate the full-period variance identities using floating-point arithmetic."""
    if x < 1 or radius < 1:
        raise ValueError("expected positive integer band edge and radius")
    size = 2*x
    harmonic = [0.0]*(size+1)
    for i in range(1,size+1):
        harmonic[i] = harmonic[i-1]+1/i
    shared = [1.0]*(size+1)
    phi = list(range(size+1))
    for p in primerange(2,size+1):
        for j in range(p,size+1,p):
            phi[j] -= phi[j]//p
        power = p
        previous = 1.0
        e = 1
        while power <= size:
            num, den = local_overlap(p,e,radius,two_sided)
            current = num/den
            jump = current-previous
            for j in range(power,size+1,power):
                if (j//power) % p:
                    shared[j] *= jump
            previous = current
            power *= p
            e += 1
    total = captured = 0.0
    for h in range(2,size+1):
        weight = (harmonic[size//h]-harmonic[x//h])/h
        total += phi[h]*weight**2
        captured += shared[h]*weight**2
    return total, captured


def neighbor_forecast(m, cutoff, bits=96):
    """Approximate the smooth conditional mean from primes <= cutoff dividing m.

    This returns an enclosure of the truncated main term, separate from
    the analytic error for the full finite-band conditional expectation.
    """
    if m < 1 or cutoff < 2:
        raise ValueError("expected positive neighbor and prime cutoff >=2")
    with ctx.workprec(bits):
        scale = arb(2).log()*arb(2).zeta()*arb(3).zeta()/arb(6).zeta()
        for p in primerange(2,cutoff+1):
            if m % p == 0:
                scale *= arb((p-1)**2)/(p*p-p+1)
        return scale


def close_divisors(n, low, high, radius):
    """Return a divisor from a supplied near-hit product, for a finite control."""
    close = [d for d in range(low,high+1) if min(n%d,(-n)%d) <= radius]
    return gcd(n,prod(close))
