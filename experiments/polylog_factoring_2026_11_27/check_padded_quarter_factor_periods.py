"""Check the shifted two-coin formula and direct factor frequencies on prime queries."""

from itertools import combinations
from math import ceil, gcd, log, sin, pi

import numpy as np
from sympy import primerange

from check_fixed_quarter_prime_padding import factored_parity, literal_parity


def centered(x, modulus):
    return (x + modulus // 2) % modulus - modulus // 2


def odd_sums(p, q):
    n = p * q
    values = [(a * p + b * q) // 2
              for a in range(1, 2*q, 2)
              for b in range(1, 2*p, 2)
              if a * p + b * q < 2*n]
    assert len(values) == len(set(values))
    return set(values)


def binary_gcd(a, b):
    while b:
        while a.bit_length() >= b.bit_length():
            a ^= b << (a.bit_length() - b.bit_length())
        a, b = b, a
    return a


def check_periods(p, q):
    n = p * q
    events = odd_sums(p, q)
    pinv, qinv = pow(p, -1, q), pow(q, -1, p)
    numerators = []
    binary_word = 0
    for d in range(n):
        event = int(d in events)
        numerator = n * event - d
        q_residue = centered(pinv * d, q)
        p_residue = centered(qinv * d, p)
        assert numerator == -p*q_residue - q*p_residue
        assert d == 0 or event != (n-d in events)
        bit = event ^ (d % 2)
        assert bit == (q_residue + p_residue) % 2
        binary_word |= bit << d
        numerators.append(numerator)
    # Roots of unity are distinct over characteristic two because n is odd.
    kernel = binary_gcd(binary_word, (1 << n) | 1)
    assert n - (kernel.bit_length() - 1) == p + q - 2
    spectrum = np.fft.fft(numerators) / n**2
    for h, value in enumerate(spectrum):
        divisor = gcd(h, n)
        expected = 0.0
        if 1 < divisor < n:
            other = n // divisor
            expected = 1 / (2 * other * abs(sin(pi * (h % other) / other)))
        assert abs(abs(value) - expected) < 1e-10
    return n


def check_predictor(p, q, error_fraction=0):
    n = p * q
    mixed = 1 + p * ((-2 * pow(p, -1, q)) % q)
    events = odd_sums(p, q)
    residual = np.array([int(d in events) - d/n for d in range(n)])
    observations = np.zeros(n)
    eligible = []
    inv4 = pow(4, -1, n)
    for ell in primerange(n, 2*n):
        k = pow(ell, -1, n)
        d = 4 * k % n
        assert n + pow(inv4 * d, -1, n) == ell
        b = factored_parity(n, mixed, n*ell)
        if n == 15:
            assert b == literal_parity(n*ell)
        report = b if 2*d > n else 1-b
        assert report == int(d in events)
        observations[d] = 2*report - 1
        eligible.append(d)

    # On this fixture, flip the answers causing the greatest score loss.
    mistakes = int(error_fraction * len(eligible))
    for d in sorted(eligible, key=lambda x: abs(residual[x]), reverse=True)[:mistakes]:
        observations[d] *= -1
    rho = float(np.mean(observations * residual))
    lower = (sum(min(d, n-d) / n for d in eligible) - mistakes) / n
    assert rho >= lower - 1e-12 and rho > 0
    cutoff = ceil(rho**-2)
    threshold = rho / (2 * (1 + log(cutoff)))
    spectrum = np.fft.fft(observations) / n
    heavy = np.flatnonzero(np.abs(spectrum) >= threshold)
    # Try the same direct gcd on every returned index, including gate frequencies.
    recovered = {gcd(int(h), n) for h in heavy} - {1, n}
    assert recovered and all(n % factor == 0 for factor in recovered)
    strongest = max((abs(spectrum[h]), h) for h in heavy if 1 < gcd(int(h), n) < n)
    print(f"N={n}, primes={len(eligible)}, flips={mistakes}, score={rho:.5f}, "
          f"threshold={threshold:.6f}, factor frequency={strongest[1]}, "
          f"gcd={gcd(int(strongest[1]), n)}")


if __name__ == "__main__":
    pairs = list(combinations(primerange(3, 44), 2))
    total = sum(check_periods(p, q) for p, q in pairs)
    print(f"Exact identities, binary complexity and DFT magnitudes at {total} indices "
          f"across {len(pairs)} semiprimes")
    for pair in ((3, 5), (3, 197), (17, 193), (101, 109)):
        check_predictor(*pair)
    check_predictor(101, 109, 0.20)
