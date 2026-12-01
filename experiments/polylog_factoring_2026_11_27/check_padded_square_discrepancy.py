"""Frozen, paired quadratic-character tests of padded even-parity excess."""

from math import gcd, isqrt, sqrt
from random import Random

import numpy as np
from sympy import jacobi_symbol, primerange


DESIGNS = ((2203, 3001, 20261130), (4001, 5401, 20261201))
MODULI = 24
SAMPLES = 131_072


def sieve(limit):
    mask = np.ones(limit+1, dtype=bool)
    mask[:2] = False
    for p in range(2, isqrt(limit)+1):
        if mask[p]:
            mask[p*p::p] = False
    return np.flatnonzero(mask)


def draw_pairs(low, high, seed):
    primes = list(primerange(low, high))
    Random(seed).shuffle(primes)
    pairs = [tuple(sorted(pair)) for pair in zip(primes[:2*MODULI:2],
                                                primes[1:2*MODULI:2], strict=True)]
    assert len(pairs) == MODULI and all(p < q < 2*p for p, q in pairs)
    assert len({p for pair in pairs for p in pair}) == 2*MODULI
    return pairs


def jacobi_many(numerators, denominators):
    """Binary Jacobi with one fixed or one distinct odd denominator per row."""
    den = np.broadcast_to(denominators, numerators.shape).copy()
    num = numerators % den
    signs = np.ones_like(num)
    while np.any(num):
        active = num > 0
        # The powers of two here and their exponents are exactly representable.
        _, exp = np.frexp(np.where(active, num & -num, 1))
        v2 = exp-1
        odd = num >> v2
        flip_two = (v2 % 2 == 1) & ((den % 8 == 3) | (den % 8 == 5))
        flip_odd = (odd % 4 == 3) & (den % 4 == 3)
        signs *= np.where(active & (flip_two ^ flip_odd), -1, 1)
        next_den = np.where(active, odd, den)
        num = np.where(active, den % next_den, 0)
        den = next_den
    return np.where(den == 1, signs, 0)


def public_scores(n, ell):
    k = np.fromiter((pow(int(x), -1, n) for x in ell), dtype=np.int64)
    folded = (4*k) % n
    d = np.minimum(folded, n-folded)
    square = d*d
    highest = square // n
    highest -= 1-highest%2
    m = np.zeros_like(d)
    square_residues = np.array([i in (0,1,4,9) for i in range(16)])
    for offset in range(0,16,2):
        candidate = highest-offset
        allowed = square_residues[(square-candidate*n) % 16]
        m = np.where((m == 0) & (candidate > 0) & allowed, candidate, m)
    t = square-m*n
    assert np.all(t[m > 0] < 16*n)
    # All fixture t are below 2^53. The final equality is an integer check.
    assert t.max() < 2**53
    root = np.sqrt(t).astype(np.int64)
    assert np.all(root*root <= t) and np.all((root+1)*(root+1) > t)
    bulk = (8*d >= n) & (m > 0)
    witness = bulk & (root*root == t)
    divisors = np.gcd(n, d[witness]-root[witness])
    assert np.all((1 < divisors) & (divisors < n))
    active = bulk & ~witness
    near = isqrt(n)+1
    near += 1-near%2
    prime_sign = jacobi_many(t, ell)
    near_sign = jacobi_many(t, np.int64(near))
    for i in (0, len(ell)//2, len(ell)-1):
        assert prime_sign[i] == jacobi_symbol(int(t[i]), int(ell[i]))
        assert near_sign[i] == jacobi_symbol(int(t[i]), near)
    return k, d, witness, active, near, np.where(active, prime_sign, 0), np.where(active, near_sign, 0)


def labels(p, q, ell, k, d):
    n = p*q
    u = 1+p*((-2*pow(p,-1,q)) % q)
    v = (4*u*k) % n
    e = np.minimum(v,n-v)
    even = (e < d) & ((e-d) % 2 == 1)
    # Verify the raw oracle convention independently on three auxiliary primes.
    for i in (0,len(k)//2,len(k)-1):
        aux = int(ell[i])
        inv = pow(n,-1,aux)
        roots = [(z+n*((a-z)*inv % aux)) % (n*aux)
                 for z in (1,-1,u,-u) for a in (-1,1)]
        assert len(set(roots)) == 8
        assert (sum(1 < x <= n*aux//4 for x in roots) % 2 == 0) == even[i]
    return even


def test_one(pair, primes, seed):
    p, q = pair
    n = p*q
    eligible = primes[primes.searchsorted(n+1):primes.searchsorted(2*n)]
    rng = np.random.Generator(np.random.PCG64(seed+n))
    ell = rng.choice(eligible, size=SAMPLES, replace=False)
    k, d, witness, active, near, prime_sign, near_sign = public_scores(n, ell)
    even = labels(p,q,ell,k,d)
    assert np.all(even[witness])
    residual = even.astype(np.int64)*n-d
    scores = [np.mean(weight*residual)/n for weight in (prime_sign, near_sign, witness)]
    return (n, len(eligible), int(witness.sum()), active.mean(), np.mean(even),
            d.mean()/n, *scores, gcd(near,n) > 1)


def summarize(records):
    data = np.array(records)
    print(f"moduli={len(data)} sampled={len(data)*SAMPLES} eligible={int(data[:,1].sum())} "
          f"exact_hits={int(data[:,2].sum())} active={data[:,3].mean():.6f} "
          f"even={data[:,4].mean():.6f} d/N={data[:,5].mean():.6f} "
          f"nonunit_near={int(data[:,9].sum())}")
    for column, name in ((6,'padding-prime'), (7,'near-sqrt'), (8,'exact-square')):
        values = data[:,column]
        mean = values.mean()
        hw = 2.068658*values.std(ddof=1)/sqrt(len(values))  # 97.5th t quantile, 23 df.
        print(f"{name}: paired_excess={mean:+.8f}, CI=[{mean-hw:+.8f},{mean+hw:+.8f}], "
              f"range=[{values.min():+.8f},{values.max():+.8f}], "
              f"positive_moduli={sum(values>0)}/{len(values)}")
    print('N witness_hits padding_prime_excess near_sqrt_excess exact_square_excess')
    for row in data:
        print(f"{int(row[0])} {int(row[2])} {row[6]:+.8f} {row[7]:+.8f} {row[8]:+.8f}")


def main():
    cohorts = [draw_pairs(*design) for design in DESIGNS]
    primes = sieve(2*max(p*q for cohort in cohorts for p,q in cohort))
    for (low, high, seed), pairs in zip(DESIGNS, cohorts, strict=True):
        print(f"Factors in [{low},{high}), seed={seed}")
        summarize([test_one(pair, primes, seed) for pair in pairs])


if __name__ == '__main__':
    main()
