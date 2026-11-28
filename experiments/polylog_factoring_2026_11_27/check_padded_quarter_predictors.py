"""Compare preregistered public padded-quarter predictors on disjoint moduli."""

from math import gcd, isqrt, sqrt
from random import Random

import numpy as np
from sympy import primerange


SEED = 20261128
TRAIN = 18
FEATURES = {"jacobi": (1,), "residues": (2,), "euclid": (3,),
            "geometry": (4,), "joint": (1, 2, 3, 4)}
RADICES = (8, 2, 64, 16, 3)


def jacobi(a, n):
    sign = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                sign = -sign
        if a % 4 == n % 4 == 3:
            sign = -sign
        a, n = n % a, a
    return sign if n == 1 else 0


def quarter(value, modulus):
    reduced = value % modulus
    return np.where(4 * np.minimum(reduced, modulus-reduced) <= modulus, 1, -1)


def public_features(n, primes):
    k = np.fromiter((pow(int(ell), -1, n) for ell in primes), dtype=np.int64)
    shift = (2*k) % n
    triangle = (n - 4*np.minimum(shift, n-shift)) / n
    bins = np.minimum(7, ((triangle+1)*4).astype(int))
    symbols = np.fromiter((jacobi(int(x), n) for x in k), dtype=np.int64)
    assert np.all(np.abs(symbols) == 1)
    residues = ((n % 8)//2 * 4 + (primes % 8)//2) * 4 + k % 4
    first, remainder = np.divmod(n, k)
    second = k // np.maximum(1, remainder)
    euclid = 4*(np.minimum(first, 4)-1) + np.minimum(second, 4)-1

    # One ratio guess, p:q near 1:1.5, with no trial division or search for factors of n.
    small = isqrt((2*n)//3)
    small -= 1-small % 2
    large = 2*((n+small)//(2*small))+1
    # Inspect the closest odd candidates; break exact distance ties downward.
    large = min((large-2, large), key=lambda x: (abs(x*small-n), x))
    choices = sorted((large-2, large, large+2), key=lambda x: (abs(x*small-n), x))
    large = next((x for x in choices if gcd(small,x) == 1), None)
    geometry = np.zeros(len(k), dtype=np.int64)
    if large is not None and small*large != n:
        surrogate = small*large
        root = 1 + small*((-2*pow(small,-1,large)) % large)
        geometry = quarter((root+1)*k, surrogate)*quarter((root-1)*k, surrogate)
    return k, triangle, (bins, (symbols+1)//2, residues, euclid, geometry+1)


def ground_truth(p, q, primes, k):
    n = p*q
    root = 1+p*((-2*pow(p,-1,q)) % q)
    signs = quarter((root+1)*k,n)*quarter((root-1)*k,n)
    # Check three auxiliary primes per modulus using the raw eight-root enumeration.
    for index in (0, len(primes)//2, len(primes)-1):
        ell = int(primes[index])
        lifts = [(z+n*((delta-z)*pow(n,-1,ell) % ell)) % (n*ell)
                 for z in (1,-1,root,-root) for delta in (-1,1)]
        assert len(set(lifts)) == 8
        raw = sum(1<x<=n*ell//4 for x in lifts) % 2
        known = sum(1<x<=n*ell//4 for x in lifts[:4]) % 2
        assert signs[index] == 1-2*((raw+known) % 2)
        assert (1-2*raw) == -quarter(2*k[index], n)*signs[index]
    return signs


def cell(columns, indices):
    code = columns[0].copy()
    size = RADICES[0]
    for i in indices:
        code = code*RADICES[i]+columns[i]
        size *= RADICES[i]
    return code, size


def auxiliary_fold(primes):
    # SplitMix64 gives a fixed split by prime identity across all moduli.
    x = primes.astype(np.uint64) + np.uint64(0x9E3779B97F4A7C15)
    x = (x ^ (x >> 30))*np.uint64(0xBF58476D1CE4E5B9)
    x = (x ^ (x >> 27))*np.uint64(0x94D049BB133111EB)
    return ((x ^ (x >> 31)) & 1).astype(int)


def rows(pair, auxiliary):
    p, q = pair
    n = p*q
    primes = auxiliary[auxiliary.searchsorted(n+1):auxiliary.searchsorted(2*n)]
    k, triangle, columns = public_features(n, primes)
    return triangle, columns, ground_truth(p, q, primes, k), auxiliary_fold(primes)


def fit(train_pairs, auxiliary):
    totals = {}
    for pair in train_pairs:
        triangle, columns, truth, folds = rows(pair, auxiliary)
        for name, indices in FEATURES.items():
            codes, size = cell(columns, indices)
            if name not in totals:
                totals[name] = np.zeros((2, size)), np.zeros((2, size))
            counts, errors = totals[name]
            for fold in (0,1):
                mask = folds == fold
                weight = 1000 / mask.sum()  # Equal weight per training modulus and fold.
                counts[fold] += weight*np.bincount(codes[mask], minlength=size)
                errors[fold] += weight*np.bincount(codes[mask],
                    weights=(truth-triangle)[mask], minlength=size)
    return {name: errors/(counts+8) for name, (counts, errors) in totals.items()}


def evaluate(test_pairs, auxiliary, fitted):
    names = ("baseline", *FEATURES)
    outcomes = {name: [] for name in names}
    for pair in test_pairs:
        triangle, columns, truth, folds = rows(pair, auxiliary)
        n = pair[0]*pair[1]
        for name in names:
            score = triangle
            if name in FEATURES:
                codes, _ = cell(columns, FEATURES[name])
                score = triangle + fitted[name][1-folds,codes]
            predicted = np.where(score >= 0, 1, -1)
            correct = np.mean(predicted == truth)
            conditional = np.mean(predicted*(truth-triangle))
            outcomes[name].append((n, len(truth), correct, conditional))
    return {name: np.array(values) for name, values in outcomes.items()}


def summarize(outcomes):
    baseline = outcomes["baseline"]
    assert len(baseline) == 21
    print(f"held-out moduli={len(baseline)}, eligible primes={int(baseline[:,1].sum())}")
    for name, data in outcomes.items():
        gain = data[:,2]-baseline[:,2]
        halfwidth = 2.085963 * np.std(gain, ddof=1)/sqrt(len(gain))  # t(20), 97.5%.
        residual = data[:,3]
        residual_hw = 2.085963 * np.std(residual, ddof=1)/sqrt(len(gain))
        print(f"{name:9s} acc={data[:,2].mean():.6f} gain={gain.mean():+.6f} "
              f"CI=[{gain.mean()-halfwidth:+.6f},{gain.mean()+halfwidth:+.6f}] "
              f"residual={residual.mean():+.6f} residual_hw={residual_hw:.6f} "
              f"win/tie/loss={sum(gain>0)}/{sum(gain==0)}/{sum(gain<0)}")
    print("N eligible baseline_accuracy joint_accuracy paired_difference joint_residual")
    for base, joint in zip(baseline, outcomes["joint"], strict=True):
        print(f"{int(base[0])} {int(base[1])} {base[2]:.6f} {joint[2]:.6f} "
              f"{joint[2]-base[2]:+.6f} {joint[3]:+.6f}")


def main():
    pool = list(primerange(521,1042))
    Random(SEED).shuffle(pool)
    pairs = [tuple(sorted(pair)) for pair in zip(pool[::2], pool[1::2], strict=True)]
    assert len(pairs) == 39 and all(2*p>q>p for p,q in pairs)
    assert len({p for pair in pairs for p in pair}) == 2*len(pairs)
    # Locked size-shift replication of the same fitted tables, including the Euclid ablation.
    larger = list(primerange(1049,2081))
    Random(SEED+1).shuffle(larger)
    replication = [tuple(sorted(pair)) for pair in zip(larger[:42:2], larger[1:42:2], strict=True)]
    assert all(2*p>q>p for p,q in replication)
    auxiliary = np.fromiter(primerange(1,2*max(p*q for p,q in pairs+replication)), dtype=np.int64)
    fitted = fit(pairs[:TRAIN], auxiliary)
    print("Test band [521,1042)")
    summarize(evaluate(pairs[TRAIN:], auxiliary, fitted))
    print("Replication band [1049,2081), same fitted tables")
    summarize(evaluate(replication, auxiliary, fitted))


if __name__ == "__main__":
    main()
