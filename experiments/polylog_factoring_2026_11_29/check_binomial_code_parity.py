"""Direct checks of the modular binomial, cyclic subset counts and the VT parity test."""
from itertools import combinations
from math import comb, gcd, isqrt

import numpy as np


def cyclic_subset_counts(n, multiplier):
    """Count N-element subsets of labelled repeated residues, reducing every count mod N."""
    counts = np.zeros((n + 1, n), dtype=np.int64)
    counts[0, 0] = 1
    for _ in range(1 + multiplier * n):
        for residue in range(n):
            counts[1:] = (counts[1:] + np.roll(counts[:-1], residue, axis=1)) % n
    return counts[n].tolist()


def syndrome_parities(n, limit):
    """Bit b of row k counts k-subsets of 1,...,N-1 with sum b modulo N, in F_2."""
    rows = [1] + [0] * limit
    mask = (1 << n) - 1
    for j in range(1, n):
        for k in range(min(j, limit), 0, -1):
            prev = rows[k - 1]
            rows[k] ^= ((prev << j) & mask) | (prev >> (n - j))
    return rows


def find_first_even(n, parity):
    """Only the public N and parity(k) enter the search, including on unbalanced pairs."""
    cap = (isqrt(n) - 1) // 2
    lo, hi = 0, 1  # Index i represents odd weight 2*i+1. Weight 1 has odd count.
    while True:
        hi = min(hi, cap)
        if parity(2 * hi + 1) == 0:
            break
        if hi == cap:
            raise ValueError("no threshold under the semiprime promise")
        lo, hi = hi, 2 * hi + 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if parity(2 * mid + 1):
            lo = mid
        else:
            hi = mid
    return 2 * hi + 1


def check_bins():
    checked = 0
    for p, q, multipliers in ((3, 5, (0, 1, 3, 5)), (3, 7, (1, 2)),
                              (5, 7, (1, 4, 5)), (7, 11, (1,)), (3, 13, (1, 2, 3))):
        n = p * q
        for t in multipliers:
            counts = cyclic_subset_counts(n, t)
            a = 1 + t * n
            # Exact integer character values, used only for independent validation.
            bp = comb(a * q, q)
            u = (bp - a) // q
            assert counts == [(int(b == 0) + (u if b % p == 0 else 0)) % n for b in range(n)]
            assert sum(counts) % n == comb(a * n, n) % n
            if q < 2 * p:
                assert counts[0] == 1 + q * (t % p)
                assert u % n == t * q % n
            checked += len(counts)
    print(f"{checked} repeated-residue bins verified, including balanced and unbalanced inputs")


def check_codes():
    primes = [p for p in range(3, 48, 2) if all(p % d for d in range(2, isqrt(p) + 1))]
    pairs = list(combinations(primes, 2)) + [(3, 199), (5, 397), (7, 373), (101, 131)]
    readings = calls = 0
    for p, q in pairs:
        n = p * q
        bound = isqrt(n)
        rows = syndrome_parities(n, bound)
        all_bins = (1 << n) - 1
        subgroup = sum(1 << b for b in range(0, n, p))
        for j in range(1, bound + 1):
            # Adding the label zero gives the full group row on the left.
            full_row = rows[j] ^ rows[j - 1]
            binomial_parity = int((j & n) == j)
            if gcd(j, n) == 1:
                assert full_row == binomial_parity * all_bins
            if j == p:
                assert full_row == (subgroup ^ ((1 - binomial_parity) * all_bins))

        for k in range(1, bound + 1, 2):
            observed = (rows[k] >> 1) & 1
            digit = k // p
            expected = int((digit & (q - 1)) == digit)
            assert observed == expected
            if k < 2 * p:
                assert observed == int(k < p)
            if k < 8 and n <= 21:
                brute = sum(sum(xs) % n == 1 for xs in combinations(range(1, n), k))
                assert brute % 2 == observed
            readings += 1

        def read(k):
            nonlocal calls
            calls += 1
            return (rows[k] >> 1) & 1

        assert find_first_even(n, read) == p
        if (p, q) == (101, 131):
            example = [(k, (rows[k] >> 1) & 1) for k in (95, 97, 99, 101, 103, 105)]
            print(f"N={n}, directly counted (weight, parity): {example}")
    print(f"{len(pairs)} semiprimes split from {calls} parity queries; {readings} odd weights checked")


def order_of_two(s):
    power, degree = 2 % s, 1
    while power != 1:
        power, degree = 2 * power % s, degree + 1
    return degree


def check_first_even_for_odd_integers():
    for n in range(3, 122, 2):
        rows = syndrome_parities(n, n - 1)
        first_even = next((k for k in range(1, n, 2) if ((rows[k] >> 1) & 1) == 0), None)
        least_factor = next((d for d in range(3, isqrt(n) + 1, 2) if n % d == 0), None)
        assert first_even == least_factor
    print("First even count agrees with the least proper prime divisor on all odd N from 3 to 121")


def check_small_fields():
    for p, q in ((5, 7), (23, 37), (101, 131), (383, 503)):
        n = p * q
        first = min(order_of_two(p), order_of_two(q))
        assert next(d for d in range(1, first + 1) if gcd(n, (1 << d) - 1) > 1) == first
        print(f"N={n}, first extension degree with a nontrivial N-th root: {first}")


if __name__ == "__main__":
    check_bins()
    check_codes()
    check_first_even_for_odd_integers()
    check_small_fields()
