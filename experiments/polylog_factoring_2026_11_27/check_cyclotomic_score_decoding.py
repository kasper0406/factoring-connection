"""Test soft CRT decoding on supplied scores. Requires numpy, sympy, python-flint."""
from math import comb, gcd, isqrt, log, prod, sqrt
from random import Random

import numpy as np
from flint import fmpz_mat, fmpz_poly
from sympy import primerange

from check_cyclotomic_fekete import jacobi


def labels(n, ell, k):
    options = {k*k % ell, (k*k + 4*n) % ell}
    if k:
        options.add((k + n*pow(k, -1, ell))**2 % ell)
    return options


def label_scores(n, ell, values):
    fourier = abs(np.fft.fft(values)) / ell
    weights = np.zeros(ell)
    for k, value in enumerate(fourier):
        for residue in labels(n, ell, k):
            weights[residue] = max(weights[residue], value)
    assert sum(weights**2) <= 3.0000001
    return weights


def short_polynomial(bound, degree, blocks):
    """Build scaled CRT rows with local multiplicities and reduce by LLL."""
    moduli = [ell**max(t.values()) for ell, t in blocks]
    modulus = prod(moduli)
    lifts = [(modulus // m) * pow(modulus // m, -1, m) for m in moduli]
    remaining = [dict(t) for _, t in blocks]
    local = [[1] for _ in blocks]
    rows = []
    for j in range(degree+1):
        leading = prod(ell**max(counts.values()) for (ell, _), counts
                       in zip(blocks, remaining))
        row = []
        for h in range(j):
            entry = sum((leading * q[h] % m) * lift
                        for q, m, lift in zip(local, moduli, lifts)) % modulus
            if entry > modulus // 2:
                entry -= modulus
            row.append(entry * bound**h)
        rows.append(row + [leading * bound**j] + [0] * (degree-j))
        for i, counts in enumerate(remaining):
            r = max(counts, key=counts.get)
            if counts[r]:
                counts[r] -= 1
            else:
                r = 0
            q = local[i]
            local[i] = [((q[h-1] if h else 0) - r * (q[h] if h < len(q) else 0))
                        % moduli[i] for h in range(len(q)+1)]
    shortest = fmpz_mat(rows).lll().tolist()[0]
    assert all(int(v) % bound**i == 0 for i, v in enumerate(shortest))
    return fmpz_poly([int(v) // bound**i for i, v in enumerate(shortest)])


def main():
    p, q = 23, 37
    n, message = p*q, (p+q)**2
    bound = n*n
    rng = Random(2026112809)
    orders = list(primerange(101, 1000))
    good = set(rng.sample(orders, 2*len(orders)//5))
    blocks = []
    covariance = 0
    log_mass = 0
    flat_ratio = 0
    for i, ell in enumerate(orders):
        j = np.arange(ell)
        angle = 2*np.pi*j/ell
        target = ((2*np.sin(np.pi*((j*p) % ell)/ell)
                   * 2*np.sin(np.pi*((j*q) % ell)/ell))**2 - 4)
        k = p if ell in good else rng.randrange(1, ell)
        score = np.cos(angle*k)
        if i % 2:
            score = 0.72*score + 0.28*np.cos(angle*rng.randrange(1, ell))
        score *= rng.choice([-1, 1])
        corr = abs(np.mean(score * target))
        weights = label_scores(n, ell, score)
        assert weights[message % ell] + 1e-10 >= corr/12
        multiplicities = {r: int(4.5*w) for r, w in enumerate(weights) if 4.5*w >= 1}
        blocks.append((ell, multiplicities))
        covariance += corr*log(ell)
        log_mass += log(ell)
        quadratic = np.cos((2*np.pi/ell) * (j*j % ell))
        flat_ratio = max(flat_ratio, abs(np.mean(quadratic*target))*sqrt(ell)/12)
    assert flat_ratio <= 1+1e-9
    determinant_budget = sum(log(ell)*sum(t*(t+1)//2 for t in counts.values())
                             for ell, counts in blocks)
    degree = max(1, round(sqrt(2*determinant_budget/log(bound))))
    poly = short_polynomial(bound, degree, blocks)
    assert poly(message) == 0
    coeffs = list(map(int, poly.coeffs()))
    for ell, counts in blocks:
        for r, t in counts.items():
            for order in range(t):
                modulus = ell**(t-order)
                derivative = sum(comb(i, order)*coeffs[i]*pow(r, i-order, modulus)
                                 for i in range(order, len(coeffs)))
                assert derivative % modulus == 0
    verified = []
    for root, _ in poly.roots():
        v = int(root)
        if v < 0 or isqrt(v)**2 != v or v < 4*n:
            continue
        gap = isqrt(v-4*n)
        if gap*gap == v-4*n:
            factor = gcd(n, (isqrt(v)-gap)//2)
            if 1 < factor < n:
                verified.append(factor)
    assert p in verified
    print(f"{len(orders)} primes, {len(good)} planted frequencies, "
          f"weighted mean absolute correlation {covariance/log_mass:.5f}.")
    print(f"Degree bound {degree}, recovered integer {message} and verified factor {p}.")
    print(f"Largest observed quadratic-score correlation / (12/sqrt(ell)): {flat_ratio:.5f}.")


def verify_floor_score():
    count = 0
    for n in (1009*2017, 65537*99991, (2**61-1)*(2**31-1)):
        for ell in primerange(101, 160):
            for j in range(ell):
                quotient, r = divmod(n*j, ell)
                assert jacobi(quotient, n) == jacobi(-ell*r, n)
                count += 1
    print(f"Public rational-floor Jacobi identity: {count} exact entries.")


if __name__ == "__main__":
    main()
    verify_floor_score()
