"""Preregistered Dedekind score on actual padding primes. Run with PYTHONPATH=."""
from math import gcd, sqrt

import numpy as np

from check_padded_square_discrepancy import draw_pairs, labels, sieve
from src.newfamily.recip import dedekind6

DESIGNS = ((1501, 2101, 28301), (5501, 6301, 28302))
SAMPLES = 32_768


def dedekind_sign(numerators, inverses, n):
    """Barkan-Hickerson-Knuth evaluated on coprime fixed-width fixture arguments."""
    hi = np.full_like(numerators, n)
    lo = numerators.copy()
    alternating_sum = np.zeros_like(lo)
    odd_length = np.zeros_like(lo, dtype=bool)
    sign = 1
    while np.any(lo):
        active = lo != 0
        denominator = np.where(active, lo, 1)
        alternating_sum += np.where(active, sign * (hi // denominator), 0)
        odd_length ^= active
        hi, lo = np.where(active, lo, hi), hi % denominator
        sign = -sign
    return np.sign(n * (alternating_sum - np.where(odd_length, 3, 1)) + numerators + inverses)


def public_score(n, ell):
    k = np.fromiter((pow(int(prime), -1, n) for prime in ell), dtype=np.int64)
    unfolded = 4 * k % n
    d = np.minimum(unfolded, n - unfolded)
    inverse = np.where(unfolded == d, ell, -ell) * pow(4, -1, n) % n
    signs = dedekind_sign(d, inverse, n)
    for index in (0, len(d) // 2, len(d) - 1):
        assert signs[index] == np.sign(dedekind6(int(d[index]), n))
    return k, d, signs


def check_exact_formula():
    for n in range(3, 175, 2):
        d = np.array([i for i in range(1, n) if gcd(i, n) == 1])
        inverse = np.array([pow(int(i), -1, n) for i in d])
        exact = [np.sign(dedekind6(int(i), n)) for i in d]
        np.testing.assert_array_equal(dedekind_sign(d, inverse, n), exact)


def experiment(pair, primes, seed):
    p, q = pair
    n = p * q
    eligible = primes[primes.searchsorted(n+1):primes.searchsorted(2*n)]
    # Keep products used by the fixture's vectorized inverses and label checks in int64.
    assert 4 * n**2 < np.iinfo(np.int64).max
    means, controls = [], []
    for stream in np.random.SeedSequence([seed, n]).spawn(2):
        ell = np.random.default_rng(stream).choice(eligible, size=SAMPLES, replace=True)
        k, d, score = public_score(n, ell)
        target = labels(p, q, ell, k, d).astype(float) - d / n
        means.append(np.mean(score * target))
        controls.append(np.mean(np.abs(target)))
    assert min(controls) > 0
    return means[0], means[1], np.mean(controls)


def summarize(values):
    mean = float(np.mean(values))
    radius = 2.068658 * np.std(values, ddof=1) / sqrt(len(values))
    return f"{mean:+.9f} [{mean-radius:+.9f}, {mean+radius:+.9f}]"


def main():
    check_exact_formula()
    cohorts = [draw_pairs(*design) for design in DESIGNS]
    primes = sieve(2 * max(p*q for pairs in cohorts for p, q in pairs))
    for (_, _, seed), pairs in zip(DESIGNS, cohorts, strict=True):
        observations = [experiment(pair, primes, seed) for pair in pairs]
        a, b, control = np.array(observations).T
        print(f"seed {seed}, {len(a)} moduli, {2*len(a)*SAMPLES} queries")
        print("signed", summarize((a+b)/2), "squared", summarize(a*b),
              "positive control", f"{np.mean(control):.6f}")
        for (p, q), left, right in zip(pairs, a, b, strict=True):
            print(f"{p*q} {left:+.8f} {right:+.8f}")


if __name__ == "__main__":
    main()
