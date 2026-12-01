"""Compare the public truncated Jacobi sum with two independent definitions."""
from itertools import combinations, product
from math import pi, sqrt

import numpy as np
from sympy import primerange

from check_cyclotomic_fekete import jacobi


def phases(n, ell):
    a = np.arange(1, ell)
    c = a * (n % ell) % ell
    eps = 1 if n % 4 == 1 else 1j
    return c, 1j * eps * jacobi(-ell, n) * (1 - np.exp(2j*pi*c/ell))


def prefix(n, ell, cutoff):
    c, phase = phases(n, ell)
    sums = np.zeros(ell)
    for m in range(1, cutoff + 1):
        sums[m % ell] += jacobi(m, n) / m
    parity = jacobi(-1, n)
    return ell * phase * (sums[c] - parity * sums[-c]) / (2*pi)


def cotangent(n, ell):
    c, phase = phases(n, ell)
    bins = np.zeros(ell)
    for m in range(1, n * ell):
        if m % ell:
            bins[m % ell] += jacobi(m, n) / np.tan(pi * m / (n * ell))
    return phase * bins[c] / (2*n)


def dense(p, q, ell):
    def legendre_table(r):
        table = -np.ones(r, dtype=np.int8)
        units = np.arange(1, r)
        table[(units*units) % r] = 1
        table[0] = 0
        return table
    lp, lq = legendre_table(p), legendre_table(q)
    bins = np.zeros(ell)
    n = p*q
    for start in range(0, n, 65536):
        x = np.arange(start, min(n, start+65536))
        bins += np.bincount(x % ell, weights=lp[x % p] * lq[x % q], minlength=ell)
    return (ell * np.fft.ifft(bins) / sqrt(n))[1:]


def main():
    exact_errors = []
    for p, q, ell in [(3, 7, 5), (5, 7, 11), (5, 13, 7), (7, 11, 13),
                      (13, 17, 7), (11, 19, 17)]:
        direct = dense(p, q, ell)
        exact_errors.extend(abs(direct - cotangent(p*q, ell)))
    assert max(exact_errors) < 1e-10
    print(f"Finite cotangent identity: {len(exact_errors)} readings, "
          f"maximum complex error {max(exact_errors):.2e}.")
    ell, scale = 7, 900
    groups = {r: [p for p in primerange(scale, 2*scale) if p % 56 == r]
              for r in (1, 9, 25)}
    for label, cohort in [('1,1', combinations(groups[1], 2)),
                          ('9,25', product(groups[9], groups[25]))]:
        diffs = {cutoff: [] for cutoff in (64, 512, 4096)}
        count = 0
        for p, q in cohort:
            direct = dense(p, q, ell)
            count += 1
            for cutoff in diffs:
                diffs[cutoff].extend(abs(direct - prefix(p*q, ell, cutoff))**2)
        errors = [sqrt(np.mean(v)) for v in diffs.values()]
        print(f"Factor classes ({label}), {count} pairs, all {ell-1} roots: "
              f"prefix RMS errors at 64/512/4096 = " +
              ", ".join(f"{v:.5f}" for v in errors))
    reading = ((2*np.sin(pi/7))**2 /
               ((2*np.sin(2*pi/7)) * (2*np.sin(4*pi/7))))
    print(f"True cyclotomic magnitudes at exp(2 pi i/7): 1 and {reading:.8f}.")


if __name__ == "__main__":
    main()
