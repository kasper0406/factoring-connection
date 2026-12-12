"""Finite controls for five-row-sieve.md. Uses integer arithmetic throughout."""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import isqrt, prod

from sympy import factorint, primerange


def stability():
    # Allow a wider range than the conclusion [-13, 4].
    options = set()
    for a in range(-2, 9):
        for b, c in product((a-1, a), repeat=2):
            for total in (-1, 0, 1):
                d = total-a-b-c
                if d <= a:
                    options.update(permutations((a, b, c, d)))
    starts = defaultdict(list)
    for row in options:
        for i in range(5):
            starts[row[:i]].append(row)
    counts = Counter()

    def extend(rows):
        i = len(rows)
        if i == 5:
            weights = sum(rows, ())
            counts[min(weights), max(weights)] += 1
            return
        for row in starts[tuple(r[i-1] for r in rows)]:
            extend(rows+(row,))

    extend(())
    assert counts and all(-13 <= lo <= hi <= 4 for lo, hi in counts)
    print("approximate weightings", sum(counts.values()), "range",
          min(lo for lo, hi in counts), max(hi for lo, hi in counts))


def quartic():
    # Compare directly enumerated square products with the local quartic tests.
    labels = (1, 2, 4, 5, 7)
    delta = 2*prod(k-j for j, k in combinations(labels, 2))
    tested = excluded = 0
    for i in labels:
        rest = [j for j in labels if j != i]
        for r in range(1, 96):
            constants = [(j-i)*(k-i) for j, k in combinations(rest, 2)]
            if r in constants:
                j, k = next((j, k) for j, k in combinations(rest, 2)
                            if r == (j-i)*(k-i))
                for x in range(1, 10):
                    n = (x+i)**2-r
                    assert r*((x+j)**2-n)*((x+k)**2-n) == (r*(2*x+j+k))**2
                excluded += 1
                continue
            g = prod(int(p) for p, e in factorint(r).items() if e % 2 and delta % p)
            bad = delta*r*prod(r-c for c in constants)
            for p in primerange(3, 80):
                if bad % p == 0:
                    continue
                residues = {y*y % p for y in range(p)}
                values = []
                for t in range(p):
                    x = 9+g*t
                    n = (x+i)**2-r
                    values.append(prod((x+j)**2-n for j in labels) % p)
                assert values.count(0) == 4
                good = sum(y in residues for y in values)
                assert (2*good-p-4)**2 <= 9*p
                tested += 1
    print("quartic prime tests", tested, "coincident slices", excluded)


def sieve():
    # A short interval with repeated values in the same progression.
    labels = (1, 2, 5, 7, 9)
    delta = 2*prod(k-j for j, k in combinations(labels, 2))
    groups = defaultdict(list)
    for x in range(5, 300):
        for n in range(x*x, (x+1)**2):
            rows = [(x+j)**2-n for j in labels]
            f = prod(rows)
            if isqrt(f)**2 != f:
                continue
            for i, r in zip(labels, rows):
                rest = [j for j in labels if j != i]
                if any(r == (j-i)*(k-i) for j, k in combinations(rest, 2)):
                    continue
                g = prod(int(p) for p, e in factorint(r).items() if delta % p and e % 2)
                groups[i, r, g, x % g].append(x)
    repeated = 0
    for (i, r, g, b), xs in groups.items():
        ts = [(x-b)//g for x in xs]
        if len(ts) <= 1:
            continue
        repeated += 1
        # Exact product form of the larger-sieve pair-difference inequality.
        n = len(ts)
        left = 1
        for p in primerange(2, 100):
            residues = {y*y % p for y in range(p)}
            allowed = {t for t in range(p)
                       if prod(r+(j-i)*(2*(g*t+b)+j+i) for j in labels) % p in residues}
            assert all(t % p in allowed for t in ts)
            left *= p**max(0, (n*n+len(allowed)-1)//len(allowed)-n)
        right = prod((u-v)**2 for u, v in combinations(ts, 2))
        assert right % left == 0
    assert repeated
    print("quartic slices", len(groups), "with multiple inputs", repeated)


if __name__ == "__main__":
    stability()
    quartic()
    sieve()
