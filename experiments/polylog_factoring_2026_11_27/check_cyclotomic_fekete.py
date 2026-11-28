"""A classical normalized Jacobi-polynomial evaluator on the half-grid."""
import cmath
from math import pi, sin, sqrt
from random import Random

import numpy as np
from sympy import jacobi_symbol


def jacobi(a, n):
    value = 1
    a %= n
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                value = -value
        if a % 4 == n % 4 == 3:
            value = -value
        a, n = n % a, a
    return value if n == 1 else 0


def shell(n, h):
    if h == 0:
        return 0, 0
    return 1 << (h-1), min((1 << h)-1, n//2)


def interpolate(n, j, offset, samples, rng):
    """Estimate the normalized character polynomial at (j+offset)/n, |offset|<=1/2."""
    assert n % 2 and -0.5 <= offset <= 0.5
    gauss_phase = 1 if n % 4 == 1 else 1j
    if offset == 0:
        return gauss_phase*jacobi(j, n)
    shells = (n//2).bit_length()+1
    numer, denom = offset.as_integer_ratio()
    sin_offset = sin(pi*offset)
    total = 0j
    for _ in range(samples):
        lo, hi = shell(n, rng.randrange(shells))
        if lo == 0:
            shift, count = 0, 1
        else:
            shift = rng.randint(lo, hi)*rng.choice((-1, 1))
            count = 2*(hi-lo+1)
        # Cancel the grid size before converting to float. The two ratios
        # involving shift stay bounded even for a many-thousand-bit modulus.
        distance = numer-shift*denom
        angle = pi*(distance/(denom*n))
        scaled_sinc = angle/sin(angle) if angle else 1.0
        weight = (sin_offset/(pi*offset) if shift == 0
                  else (count*denom/distance)*sin_offset/pi)
        total += jacobi(j+shift, n)*cmath.exp(1j*(pi*offset-angle))*scaled_sinc*weight
    return gauss_phase*shells*total/samples


def main():
    rng = Random(2026112805)
    for p, q in [(11, 13), (31, 37), (101, 107)]:
        n = p*q
        idx = np.arange(n)
        char = np.array([jacobi(i, n) for i in range(n)])
        assert all(char[i] == jacobi_symbol(i, n) for i in rng.sample(range(n), 30))
        offset = 0.5
        table = n*np.fft.ifft(char*np.exp(2j*pi*offset*idx/n))/sqrt(n)
        errors = []
        for j in (0, n//7, n//2):
            estimated = interpolate(n, j, offset, 65536, rng)
            errors.append(abs(estimated-table[j]))
        assert max(errors) < 0.08
        theta = 2*pi*(idx+offset)/n
        denominator = (2-2*np.cos(p*theta))*(2-2*np.cos(q*theta))
        correlation = np.mean(abs(table)**2*(denominator-4))
        assert abs(correlation) < 60/p
        print(f"{p}*{q}: max sampled interpolation error {max(errors):.5f}, "
              f"centered denominator correlation {correlation:.5f}")


if __name__ == "__main__":
    main()
