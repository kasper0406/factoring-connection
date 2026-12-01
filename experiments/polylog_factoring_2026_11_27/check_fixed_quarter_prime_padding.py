"""Verify fixed-quarter parity on literal small inputs and inspect its padded Fourier signal."""

from fractions import Fraction
from itertools import product
from math import gcd

import numpy as np
from sympy import isprime, jacobi_symbol

from check_quarter_fourier import quarter
from quarter_fourier_recovery import extract_divisor, heavy_frequencies


def lifted_root(n, ell, k, z, delta):
    return (delta + ell*((z-delta)*k % n)) % (n*ell)


def fixed_quarter_signal(n, k, oracle):
    """One unscaled parity query on an eligible prime, zero otherwise."""
    if gcd(k, n) != 1:
        return 0
    ell = n + pow(k, -1, n)
    if not isprime(ell):
        return 0
    m = n*ell
    # The oracle omits ±1 globally. Remove the other known roots over ±1 mod n.
    known = sum(1 < lifted_root(n, ell, k, z, delta) <= m//4
                for z, delta in product((1, -1), repeat=2))
    return 1 - 2*((int(oracle(m)) + known) % 2)


def literal_parity(m):
    return sum(x*x % m == 1 for x in range(2, m//4+1)) % 2


def check_symbol_counterexample():
    p, q = 17, 19
    signatures = []
    parities = []
    for ell in (353, 593):
        modulus = p * q * ell
        assert p*q < ell < 2*p*q and isprime(ell)
        signatures.append(
            [jacobi_symbol(base, modulus) for base in (2, 3, 5, 7)]
            + [jacobi_symbol(ell, factor) for factor in (p, q)]
            + [jacobi_symbol(factor, ell) for factor in (p, q)]
        )
        parities.append(literal_parity(modulus))
    assert signatures[0] == signatures[1] and parities == [0, 1]


def factored_parity(n, u, m):
    # Independent CRT form x=z+n*t, using the factors only in this test oracle.
    ell = m//n
    inv = pow(n, -1, ell)
    roots = [(z+n*((delta-z)*inv % ell)) % m
             for z in (1,-1,u,-u) for delta in (1,-1)]
    assert len(set(roots)) == 8 and all(x*x % m == 1 for x in roots)
    return sum(1 < x <= m//4 for x in roots) % 2


def check(p, q, literal=False):
    n = p*q
    u = 1 + p*((-2*pow(p, -1, q)) % q)  # +1 at p, −1 at q
    def oracle(m):
        control = factored_parity(n, u, m)
        if literal:
            direct = literal_parity(m)
            assert control == direct
            return direct
        return control

    values = [fixed_quarter_signal(n, k, oracle) for k in range(n)]
    accepted = 0
    public_correct = 0
    residual_numerator = 0
    contributions = []
    for k, value in enumerate(values):
        if not value:
            continue
        accepted += 1
        truth = quarter(n, (u+1)*k)*quarter(n, (u-1)*k)
        assert value == truth
        shift = (2*k) % n
        triangle_numerator = n-4*min(shift, n-shift)
        public_prediction = 1 if triangle_numerator >= 0 else -1
        ell = n + pow(k, -1, n)
        raw_parity = oracle(n * ell)
        assert (raw_parity == 1) == (public_prediction == value)
        # Multiply the calibrated even-label identity by 2n to check it exactly.
        observed = 2 * n * int(raw_parity == 0)
        modeled = n - abs(triangle_numerator)
        residue = 4*k % n
        assert modeled == 2 * min(residue, n-residue)
        assert observed - modeled == -public_prediction * (n*value - triangle_numerator)
        public_correct += public_prediction == value
        contribution = n - value*triangle_numerator
        residual_numerator += contribution
        contributions.append(contribution)
    assert accepted == sum(isprime(ell) for ell in range(n+1, 2*n))
    mu = Fraction(accepted, n)
    residual = Fraction(residual_numerator, n*n)
    assert residual > 0 and residual >= mu*mu/4 - 2*mu/n
    # A wrong sign reverses its entire contribution. The most damaging choices
    # are exactly the largest contributions, independently of their positions.
    error_budget = accepted // 32
    worst_loss = 2 * sum(sorted(contributions, reverse=True)[:error_budget])
    worst_residual = Fraction(residual_numerator - worst_loss, n*n)
    assert worst_residual > 0
    assert residual - worst_residual <= Fraction(4 * error_budget, n)

    # Known true Fourier energies supply a deterministic reference for the tree decoder.
    spectrum = np.fft.fft(values)/n
    prefix = np.r_[0., np.cumsum(np.abs(spectrum)**2)]
    assert abs(prefix[-1] - float(mu)) < 1e-12
    modes = []
    for a, b in product((-3,-1,1,3), repeat=2):
        if a+b == 0:
            continue
        f = ((a+b)*u+a-b) % n
        if 1 < gcd(f-2*a, n) < n:
            modes.append((abs(spectrum[f]), f, a))
    peak, frequency, a = max(modes)
    assert peak > .035 and gcd(frequency-2*a, n) == p
    if min(p,q) > 6:
        recovered = heavy_frequencies(n, Fraction(1, 30), lambda lo, hi: prefix[hi+1]-prefix[lo])
        assert extract_divisor(n, recovered, 6) in (p,q)
    print(f'N={n} accepted={accepted} public_sign_correct={public_correct}/{accepted} '
          f'residual={float(residual):.5f} '
          f'worst_after_{error_budget}_flips={float(worst_residual):.5f} '
          f'mixed_peak={peak:.5f} gcd={gcd(frequency-2*a,n)} literal={literal}')


if __name__ == '__main__':
    check_symbol_counterexample()
    for p, q in ((3,5),(3,7),(5,7),(7,11),(13,17)):
        check(p, q, literal=True)
    for p, q in ((17,193),(29,43),(101,109)):
        check(p, q)
