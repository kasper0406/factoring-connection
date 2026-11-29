"""Public Fourier energy evaluator. Prime factors are used only in the test harness."""
from collections import Counter
from math import gcd, isqrt
from random import Random

import numpy as np

from relaxed_trace_check import jacobi


def selected(n, d, k):
    return jacobi(d, n // gcd(k, n)) == 1


def signal_value(n, d, value):
    divisor = gcd(value, n)
    if jacobi(d, divisor) == -1:
        return 0
    return jacobi(value, n // divisor)


def public_energy(n, a, b, d, exponent=1):
    if jacobi(d, n) != -1:
        raise ValueError("the twist must be a Jacobi-negative unit")
    arguments = (pow(x, exponent, n) for x in range(n))
    signal = [signal_value(n, d, y**3 + a*y + b) for y in arguments]
    mask = np.array([selected(n, d, k) for k in range(n)])
    powers = abs(np.fft.fft(signal))**2
    return powers[mask].sum(), powers.sum(), powers[0], np.count_nonzero(mask)


def local_labels(s, a, b):
    distribution = Counter(jacobi(x**3 + a*x + b, s) for x in range(s))
    return distribution[-1] - distribution[1], distribution[0]


def check_projection():
    rng = Random(20261129)
    total = zero = ordinary = 0
    root_profiles = set()
    primes = [p for p in range(5, 81) if all(p % i for i in range(2, isqrt(p)+1))]
    for i, p in enumerate(primes):
        for q in primes[i+1:]:
            if q >= 2*p:
                break
            n = p*q
            twists = [next(d for d in range(2, n) if jacobi(d, n) == -1 and jacobi(d, p) == e)
                      for e in (-1, 1)]
            for _ in range(2):
                a, b = rng.randrange(n), rng.randrange(n)
                if gcd(4*a**3 + 27*b**2, n) != 1:
                    continue
                for d in twists:
                    s, t = (p, q) if jacobi(d, p) == -1 else (q, p)
                    trace, roots = local_labels(s, a, b)
                    trace_t, roots_t = local_labels(t, a, b)
                    energy, norm, dc, size = public_energy(n, a, b, d)
                    expected = (t*trace)**2
                    assert abs(energy - expected) < 1e-4
                    assert abs(norm - n*t*(s-roots)) < 1e-4
                    assert abs(dc - (trace*(trace_t-roots_t))**2) < 1e-4
                    assert size == t
                    root_profiles.add((roots, roots_t))
                    if expected:
                        assert gcd(n, isqrt(round(energy))) == t
                        ordinary += 1
                    else:
                        zero += 1
                    total += 1
    print(f"{total} projections, {ordinary} proper gcds, {zero} zero energies, "
          f"{len(root_profiles)} local root-count pairs")


def find_curve(s, target):
    for a in range(s):
        for b in range(s):
            if (4*a**3 + 27*b**2) % s and local_labels(s, a, b)[0] == target:
                return a, b
    raise ValueError("requested trace not found")


def check_power_filters():
    count = 0
    for s, t in ((11, 19), (23, 31), (31, 23), (43, 61), (61, 43), (101, 131)):
        n = s*t
        d = next(d for d in range(2, n) if jacobi(d, s) == -1 and jacobi(d, t) == 1)
        a, b = 1, 2
        assert gcd(4*a**3 + 27*b**2, n) == 1
        mask = np.array([selected(n, d, k) for k in range(n)])
        phase = 2*np.pi * (np.arange(n, dtype=np.int64)**2 % n)/n
        energy_real = sum((abs(np.fft.fft(np.cos(phase)))**2)[mask])
        energy_imag = sum((abs(np.fft.fft(np.sin(phase)))**2)[mask])
        assert abs(energy_real + energy_imag - n*t) < 1e-4
        baseline, base_norm, _, _ = public_energy(n, a, b, d)
        for e in (n-1, n, n+1, 2**80 + 7):
            g = gcd(e, s-1)
            local = [jacobi(y**3 + a*y + b, s) for y in (pow(x, g, s) for x in range(s))]
            energy, norm, _, _ = public_energy(n, a, b, d, e)
            assert abs(energy - t*t*sum(local)**2) < 1e-4
            assert abs(norm - n*t*sum(value**2 for value in local)) < 1e-4
            if s > 3*g:
                assert energy/norm <= 9*g*g/(s-3*g) + 1e-12
            if e == n:
                assert abs(energy - baseline) < 1e-4 and abs(norm - base_norm) < 1e-4
            count += 1
    print(f"{count} power maps checked, including the public exponent N in both orientations")


def crt(x, y, p, q):
    return x + p * ((y-x)*pow(p, -1, q) % q)


def check_indistinguishable():
    p, q = 101, 131
    n = p*q
    d = next(d for d in range(2, n) if jacobi(d, p) == -1 and jacobi(d, q) == 1)
    previous = None
    for u, v in ((1, 9), (3, 3)):
        a_p, b_p = find_curve(p, u)
        a_q, b_q = find_curve(q, v)
        a, b = crt(a_p, a_q, p, q), crt(b_p, b_q, p, q)
        histogram = Counter(jacobi(x**3 + a*x + b, n) for x in range(n))
        assert histogram[0] == 0 and histogram[1]-histogram[-1] == u*v
        if previous is not None:
            assert histogram == previous
        previous = histogram
        energy, norm, _, _ = public_energy(n, a, b, d)
        assert abs(energy - (q*u)**2) < 1e-5
        print(f"N={n}, A={a}, B={b}, d={d}, +/- counts={histogram[1]}/{histogram[-1]}, "
              f"|T|={q*u+p*v}, sqrt(energy)={isqrt(round(energy))}, "
              f"selected fraction={energy/norm:.7f}")


if __name__ == "__main__":
    check_projection()
    check_indistinguishable()
    check_power_filters()
