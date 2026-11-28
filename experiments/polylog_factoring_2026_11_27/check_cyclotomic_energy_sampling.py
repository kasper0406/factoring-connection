"""Off-grid energy checks using exact coefficient labels and independent FFTs."""
from math import gcd, isqrt
import numpy as np
from sympy import Poly, cyclotomic_poly, symbols

from check_cyclotomic_interval_density import odd_window_count, semigroup_prefix


def interval_word(p, q, k):
    """Signed coefficients from the two-generator semigroup on [0,pq)."""
    n = p*q
    word = np.zeros(n, dtype=np.int8)
    for start in range(0, n, p):
        word[start::q] = 1
    coeff = word.copy()
    coeff[k:] -= word[:-k]
    return coeff


def rectangle_word(p, q, k):
    """Place the two rectangles directly by polynomial exponent."""
    n = p*q
    m = (pow(p, -1, q)*k) % q
    v = (k-m*p)//q
    assert m > 0 and -p < v <= 0
    coeff = np.zeros(n, dtype=np.int8)
    for i in range(m):
        coeff[i*p:i*p+(p+v)*q:q] = 1
    for i in range(m, q):
        coeff[i*p+v*q:i*p:q] = -1
    return coeff


def shifted_energy(coeff, delta):
    n = len(coeff)
    indices = np.arange(n)
    values = n*np.fft.ifft(coeff*np.exp(2j*np.pi*delta*indices/n))
    return abs(values)**2


def witness_mask(p, q, radius):
    """Full-grid validation mask. An estimator would scan gcds at a single index."""
    n = p*q
    j = np.arange(n)
    mask = np.zeros(n, dtype=bool)
    for offset in range(-radius, radius+1):
        index = (j+offset) % n
        mask |= (index != 0) & ((index % p == 0) | (index % q == 0))
    return mask


def check_small():
    grids = 0
    x = symbols("x")
    for p, q in [(3, 5), (5, 7), (7, 23), (11, 13), (13, 37), (17, 71)]:
        n = p*q
        cyclo = Poly(cyclotomic_poly(n, x), x)
        base = np.array([int(cyclo.nth(i)) for i in range(cyclo.degree()+1)])
        for k in range(1, isqrt(n)+1):
            literal = np.convolve(base, np.ones(k, dtype=np.int64))
            literal = np.pad(literal, (0, n-len(literal)))
            word = interval_word(p, q, k)
            assert np.array_equal(word, literal)
            assert np.array_equal(word, rectangle_word(p, q, k))
            weight = np.count_nonzero(word)
            assert weight == odd_window_count(p, q, k)+semigroup_prefix(p, q, k)
            for delta in (0, 0.125, 0.5, 0.99):
                energy = shifted_energy(word, delta)
                assert abs(energy.mean()-weight) < 1e-9
                grids += 1
    print(f"Literal cyclotomic convolution, rectangle signs and Parseval on {grids} grids")


def check_concentration():
    radius = 4
    for p, q in [(251, 257), (503, 509), (1009, 1013), (127, 4093)]:
        n = p*q
        mask = witness_mask(p, q, radius+1)
        max_lost = 0
        min_second_moment = float("inf")
        example = None
        for k in sorted({1, isqrt(n)//3, isqrt(n)}):
            word = rectangle_word(p, q, k)
            weight = np.count_nonzero(word)
            assert weight == odd_window_count(p, q, k)+semigroup_prefix(p, q, k)
            for delta in (0, 0.25, 0.5, 0.93):
                energy = shifted_energy(word, delta)
                assert abs(energy.mean()/weight-1) < 2e-12
                lost = energy[~mask].sum()/energy.sum()
                second = np.mean((energy/weight)**2)
                max_lost = max(max_lost, lost)
                min_second_moment = min(min_second_moment, second)
                assert second >= (1-lost)**2/mask.mean()-1e-8
                # Also exercise the actual extraction rule without access to p,q.
                if k == 1 and delta == 0.5:
                    j = int(np.argmax(energy))
                    example = next((gcd(j+h, n) for h in range(-radius-1, radius+2)
                                    if 1 < gcd(j+h, n) < n), None)
                    assert example in (p, q)
        print(f"{p}*{q}: gcd-mask fraction {mask.mean():.5f}, minimum enclosed energy "
              f"{1-max_lost:.5f}, minimum relative second moment {min_second_moment:.2f}, "
              f"verified peak divisor {example}")


if __name__ == "__main__":
    check_small()
    check_concentration()
