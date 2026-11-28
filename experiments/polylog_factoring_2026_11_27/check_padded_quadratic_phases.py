"""Score all additive phases of the public square residue on four finite fixtures."""

from math import gcd, isqrt

import numpy as np
from sympy import nextprime, primerange

from check_padded_quarter_predictors import ground_truth


def check(lower_p, lower_q):
    p, q = int(nextprime(lower_p)), int(nextprime(lower_q))
    n = p * q
    primes = np.fromiter(primerange(n, 2*n), dtype=np.int64)
    k = np.fromiter((pow(int(ell), -1, n) for ell in primes), dtype=np.int64)
    corrected = ground_truth(p, q, primes, k)
    residue = 4*k % n
    d = np.minimum(residue, n-residue)
    even = corrected != np.where(d % 2, -1, 1)
    residual = even.astype(float) - d/n
    square = d*d % n
    size = len(primes)
    occupancy = np.bincount(square, minlength=n)
    assert occupancy.max() <= 2
    bins = np.bincount(square, weights=residual, minlength=n)
    spectrum = np.fft.rfft(bins) / size
    amplitudes = np.abs(spectrum)
    average_energy = (amplitudes[0]**2 + 2*np.sum(amplitudes[1:]**2))/n
    assert np.isclose(average_energy, np.dot(bins, bins)/size**2, rtol=1e-10, atol=1e-15)
    assert average_energy <= 2*np.mean(residual**2)/size + 1e-15
    # The search over all frequencies is a labeled diagnostic, whereas these
    # four choices are specified by the public integer before any scoring.
    public = [1, 3, isqrt(n), pow(2, -1, n)]
    assert all(gcd(a, n) == 1 for a in public)
    preselected = max(amplitudes[min(a, n-a)] for a in public)
    frequencies = np.arange(len(spectrum))
    units = (frequencies % p != 0) & (frequencies % q != 0)
    peak = np.max(amplitudes[units])
    print(f"{n:8d} {size:7d} {np.sqrt(average_energy):.6f} {preselected:.6f} {peak:.6f}")


if __name__ == "__main__":
    print("       N  primes rms_all  max_four max_all_units")
    for lower_bounds in ((173, 229), (347, 659), (683, 1087), (997, 1361)):
        check(*lower_bounds)
