"""Independent small-root decoding checks. The forward reference uses factors."""
from math import gcd, isqrt, log, pi, prod, sin, sqrt
from random import Random

import numpy as np
from sympy import Poly, Symbol, cyclotomic_poly, divisors, factorint, isprime, mobius
from sympy import perfect_power, primerange, primitive_root


def residue_group(ell):
    gen = int(primitive_root(ell))
    return [pow(gen, i, ell) for i in range((ell - 1) // 2)]


def forward(n, ell, group):
    terms = [(int(d), int(mobius(n // d))) for d in divisors(n)]
    return np.array([sum(mu * log(2 * sin(pi * ((d * a) % ell) / ell))
                         for d, mu in terms if mu) for a in group])


def known_factor_coefficients(factors, ell, group):
    def index(a):
        a %= ell
        return min(a, ell - a)
    pos = {index(a): j for j, a in enumerate(group)}
    h = np.zeros(len(group), dtype=int)
    h[pos[index(prod(p ** (e - 1) for p, e in factors.items()))]] = 1
    for p in factors:
        shifted = np.roll(h, pos[index(p)])
        h = shifted - h
    return h


def decode(y, ell, group):
    kernel = [log(2 * sin(pi * a / ell)) for a in group]
    spectrum = np.fft.fft(kernel)
    bound = sqrt(sum(abs(spectrum[1:]) ** -2))
    reflected = np.zeros(len(group), dtype=complex)
    reflected[1:] = np.fft.fft(y)[1:] / spectrum[1:]
    h = np.fft.fft(reflected).real / len(group)
    return np.rint(h).astype(int), bound


def append_crt(value, modulus, residue, ell):
    digit = (residue - value) * pow(modulus, -1, ell) % ell
    return value + modulus * digit, modulus * ell


def decode_semiprime(n, ell, readings):
    frequencies = np.arange(1, ell)
    num = (2 * np.sin(pi * frequencies / ell)
           * 2 * np.sin(pi * ((frequencies * (n % ell)) % ell) / ell)) ** 2
    # Cap the exponent before exponentiating, including corrupted readings.
    den = np.exp(np.minimum(log(16), np.log(num) - 2 * readings))
    coeffs = np.rint(np.fft.fft(np.r_[0, den]).real / ell).astype(int)
    moment = sum(int(v) * pow(j, 6, ell) for j, v in enumerate(coeffs))
    s2 = (moment * pow(60 * n * n, -1, ell) + 2 * n) % ell
    return s2, coeffs


def split_with_exponent(n, exponent, rng):
    if n == 1:
        return []
    if isprime(n):
        return [n]
    if n % 2 == 0:
        return [2] + split_with_exponent(n//2, exponent, rng)
    power = perfect_power(n)
    if power:
        base, multiplicity = map(int, power)
        return split_with_exponent(base, exponent, rng) * multiplicity
    odd = exponent
    while odd % 2 == 0:
        odd //= 2
    while True:
        a = rng.randrange(1, n)
        factor = gcd(a, n)
        if factor == 1:
            v = pow(a, odd, n)
            while v != 1:
                factor = gcd(v-1, n)
                if factor > 1:
                    break
                v = v*v % n
        if 1 < factor < n:
            return (split_with_exponent(factor, exponent, rng)
                    + split_with_exponent(n//factor, exponent, rng))


def verify_forward():
    x = Symbol("x")
    rows = 0
    for n in (12, 15, 42, 64, 105):
        coeffs = [int(c) for c in Poly(cyclotomic_poly(n, x), x).all_coeffs()]
        for ell in (11, 13, 17):
            group = residue_group(ell)
            roots = np.exp(2j * pi * np.array(group)/ell)
            actual = np.log(abs(np.polyval(coeffs, roots)))
            assert max(abs(actual - forward(n, ell, group))) < 1e-10
            rows += len(group)
    print(f"Dense cyclotomic coefficient evaluation: {rows} direct readings.")


def verify_general():
    rng = np.random.default_rng(2026112807)
    split_rng = Random(2026112810)
    cases = list(range(2, 151)) + [2**11, 3**4 * 5**3, 3**3 * 11 * 29,
                                    2**3 * 3**2 * 5 * 7 * 11 * 13, 1009 * 2017]
    rows, highest_bound = 0, 0
    for n in cases:
        factors = factorint(n)
        j2 = prod(p ** (2*e - 2) * (p*p - 1) for p, e in factors.items())
        value, modulus = 0, 1
        for ell in primerange(7, 300):
            if gcd(ell, n) != 1:
                continue
            group = residue_group(ell)
            y = forward(n, ell, group)
            noise = rng.normal(size=len(group))
            noise *= 0.12 / sqrt(np.mean(noise**2))
            h, bound = decode(y + noise, ell, group)
            assert bound < 4
            assert np.array_equal(h, known_factor_coefficients(factors, ell, group))
            residue = sum(int(k) * (a*a % ell) for k, a in zip(h, group)) % ell
            value, modulus = append_crt(value, modulus, residue, ell)
            rows += 1
            highest_bound = max(highest_bound, bound)
            if modulus > n*n:
                break
        assert modulus > n*n and value == j2
        expected = sorted(p for p, e in factors.items() for _ in range(e))
        assert sorted(split_with_exponent(n, value, split_rng)) == expected
    print(f"General decoder: {len(cases)} integers, {rows} prime blocks; "
          f"maximum inverse norm {highest_bound:.6f}; RMS error 0.12.")


def verify_semiprimes():
    rng = Random(2026112808)
    cases = [(3, 5), (7, 31), (17, 43), (43, 71), (113, 337),
             (1009, 2017), (65537, 99991)]
    rows = 0
    for p, q in cases:
        n = p*q
        value, modulus = 0, 1
        for ell in primerange(101, 200):
            if n % ell == 0:
                continue
            j = np.arange(1, ell)
            def logs(k):
                return np.log(2*np.sin(pi * ((j * (k % ell)) % ell) / ell))
            y = logs(1) + logs(n) - logs(p) - logs(q)
            y += np.array([rng.uniform(-1/128, 1/128) for _ in j])
            for index in rng.sample(range(ell-1), (ell-1)//100):
                y[index] = rng.choice([-1e5, 1e5])
            residue, coeffs = decode_semiprime(n, ell, y)
            reference = np.zeros(ell, dtype=int)
            for x, u in [(0, 2), (p, -1), (-p, -1)]:
                for z, v in [(0, 2), (q, -1), (-q, -1)]:
                    reference[(x+z) % ell] += u*v
            assert np.array_equal(coeffs, reference)
            value, modulus = append_crt(value, modulus, residue, ell)
            rows += 1
            if modulus > n*n:
                break
        assert modulus > n*n and isqrt(value)**2 == value
        s = isqrt(value)
        assert (s - isqrt(s*s - 4*n)) // 2 == p
    print(f"Semiprime decoder: {len(cases)} verified splits across {rows} prime "
          "blocks, each including a corrupted reading.")


def sparse_comparisons(n, ell):
    """Build tests using only n mod ell, retaining every possible local factor."""
    options = np.arange(1, ell)
    readings = []
    labels = []
    for a in options:
        b = n * pow(int(a), -1, ell) % ell
        readings.append((2 * np.sin(pi * (options*a % ell)/ell)
                         * 2 * np.sin(pi * (options*b % ell)/ell)) ** 2)
        labels.append((a+b)**2 % ell)
    curves = np.array(readings)
    left, right = np.array([(i, j) for i in range(len(labels)) for j in range(i)
                            if labels[i] != labels[j]], dtype=int).reshape(-1, 2).T
    thresholds = np.arange(1, 128) / 8
    # A small safety margin keeps floating boundary cases out of this check.
    low = curves[:, :, None] < thresholds - 0.12500001
    high = curves[:, :, None] > thresholds + 0.12500001
    tests = []
    while len(left):
        separated = (low[left] & high[right]) | (high[left] & low[right])
        freq, t = np.unravel_index(np.argmax(separated.sum(axis=0)),
                                   separated.shape[1:])
        keep = ~separated[:, freq, t]
        assert not all(keep)
        tests.append((freq, t))
        left, right = left[keep], right[keep]
    for true in range(len(labels)):
        # Check both possible bits whenever a reading falls in the gap.
        for other in range(len(labels)):
            if labels[other] != labels[true]:
                assert any((low[true, j, t] and high[other, j, t]) or
                           (high[true, j, t] and low[other, j, t]) for j, t in tests)
    return len(tests)


def verify_comparisons():
    counts = []
    for ell in primerange(7, 38):
        for residue in range(1, ell):
            counts.append(sparse_comparisons(residue, ell))
    print(f"Binary tests: all {len(counts)} public residues at primes 7 through "
          f"37, at most {max(counts)} gap comparisons per block.")


if __name__ == "__main__":
    verify_forward()
    verify_general()
    verify_semiprimes()
    verify_comparisons()
