"""Read the fixed square index 4 on n times a single prime."""
from fractions import Fraction
from functools import lru_cache
from importlib import import_module
from math import gcd, isqrt
from random import SystemRandom

from flint import fmpz
from mpmath import mp


def public_estimate(n, ell, distortion):
    """Rational one-sided forecast using the two public CRT sign choices."""
    M = n*ell
    a = pow(ell, -1, n)
    def lower(residue):
        gap = abs(M-2*(residue % M))
        return max(1, Fraction(M*M,4*gap*gap))
    return 2*distortion*(lower(1)+lower(1-2*a*ell))


def fixed_index_flag(n, a, root_bound, distortion, read_mass):
    """Chosen function of a. The oracle sees only the integer n*ell."""
    if gcd(a,n) != 1:
        return 0
    shift = 2*a % n
    if 8*min(shift,n-shift) > n:
        return 0
    ell = n+pow(a, -1, n)
    if not fmpz(ell).is_prime():
        return 0
    order = 4*root_bound
    return int(read_mass(n*ell) > 16*distortion*root_bound*order**2)


def split_from_fixed_index(n, root_bound, distortion, read_mass, rng=None):
    """Split an odd n with at least two prime divisors. Inputs bound |H_n| and error.

    Dovetail direct small-divisor tests and decreasing Fourier thresholds. The
    reported divisor is always verified. The prime sum proof bounds when a
    Fourier threshold succeeds in the presence of large least prime factors.
    """
    if n < 3 or n % 2 == 0 or root_bound < 4 or distortion < 1:
        raise ValueError("expected odd composite, root bound >=4 and distortion >=1")
    recovery = import_module("experiments.polylog_factoring_2026_11_27.quarter_fourier_recovery")
    rng = SystemRandom() if rng is None else rng
    @lru_cache(None)
    def flag(a):
        return fixed_index_flag(n,a,root_bound,distortion,read_mass)
    threshold = Fraction(1,8)
    trial = 3
    limit = isqrt(n)
    while True:
        stop = min(2*trial,limit+1)
        for p in range(trial,stop,2):
            if n % p == 0:
                return p
        if stop > limit:
            raise ValueError("expected a composite input")
        trial = stop | 1
        error = threshold**2/8
        confidence = ((1 << 30)*(2*n-1)).bit_length()
        count = int(2*len(recovery.shells(n))**2*confidence/error**2)+1
        with mp.workprec(n.bit_length()+count.bit_length()+128):
            energy = recovery.estimator(n,flag,rng,count,precise=True)
            frequencies = recovery.heavy_frequencies(n,threshold,energy,precise=True)
        for frequency in frequencies:
            divisor = gcd(frequency,n)
            if 1 < divisor < n:
                return divisor
        # The per-stage confidence also covers the cost of the next, larger stage.
        threshold /= 2
