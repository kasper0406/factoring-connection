"""Finite controls for five-row-concentration.md. Run with assertions."""
from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt, prod

from sympy import factorint, divisors, mobius

pairs = list(combinations(range(5), 2))


def check_edges(n, labels):
    x = isqrt(n)
    rows = {i: (x+i)**2-n for i in labels}
    delta = 2*prod(j-i for i, j in combinations(labels, 2))
    owners = {}
    for i, r in rows.items():
        for p, e in factorint(r).items():
            if e % 2 and delta % p:
                owners.setdefault(int(p), []).append(i)
    assert all(len(js) == 2 for js in owners.values())
    edges = Counter()
    for p, (i, j) in owners.items():
        assert (2*x+i+j) % p == 0
        edges[i, j] += 1
    for i, j in combinations(labels, 2):
        def edge(k):
            return prod(p for p, js in owners.items() if set(js) == {i, k})
        a = edge(j)
        m = prod(edge(k) for k in labels if k not in (i, j))
        assert rows[i] % (a*m) == 0
        t = (2*x+i+j)//a
        for k in labels:
            assert rows[k] == rows[i]+(k-i)*(a*t+k-j)
            if k not in (i, j):
                assert (a*t-j+k) % edge(k) == 0
    return len(edges)


def small_examples():
    hits = Counter()
    for n in range(100, 1600):
        x = isqrt(n)
        kernels = {i: prod(p for p, e in factorint((x+i)**2-n).items() if e % 2)
                   for i in range(1, 11)}
        for labels in combinations(kernels, 5):
            ks = {kernels[i] for i in labels}
            if len(ks) != 5 or 1 in ks:
                continue
            v = prod(ks)
            if isqrt(v)**2 == v:  # no singleton or pair also excludes their complements
                hits[check_edges(n, labels)] += 1
    assert sum(hits.values())
    print("small minimal witnesses by occupied good edges", sorted(hits.items()))
    print("five-cycle good edges", check_edges(3154452682729, (75, 80, 96, 120, 150)))


def weight_test():
    # All labelled regular integer weightings on K5 with row sum 12.
    count = survivors = 0

    def visit(k, remaining, weights):
        nonlocal count, survivors
        if k == len(pairs):
            if any(remaining):
                return
            count += 1
            for v in range(5):
                row = sorted((w for e, w in zip(pairs, weights) if v in e), reverse=True)
                if row[0]*5 < 12*4 and row[0] > row[2]:
                    return
            survivors += 1
            assert set(weights) == {3}
            return
        i, j = pairs[k]
        lo = remaining[i] if j == 4 else 0
        for w in range(lo, min(remaining[i], remaining[j])+1):
            rem = remaining.copy()
            rem[i] -= w
            rem[j] -= w
            visit(k+1, rem, weights+[w])

    visit(0, [12]*5, [])
    assert survivors == 1
    print("regular weightings, survivors", count, survivors)


def pole_test():
    # Test even when distinct subset sums of shifts collide.
    count = 0
    for p in (5, 7, 11, 13):
        for k in range(1, 5):
            for shifts in product(range(1, p), repeat=k):
                coeff = [1]+[0]*(p-1)
                for h in shifts:
                    coeff = [(c-coeff[i-h]) % p for i, c in enumerate(coeff)]
                assert any(coeff)
                count += 1
    print("nonzero finite differences", count)


def fourier_test():
    # Group frequencies by their exact order and sum via Ramanujan sums.
    m, q, c = 5*7*11, 6, 13
    ds = [d for d in range(71, 198) if gcd(d, m) == 1]
    direct = Counter((d % q, t % q) for d in ds for t in range(1, 814)
                     if (d*t-c) % m == 0)
    recovered = Counter()
    for order in divisors(m):
        # A primitive sum of order l is sum_{b|l, b|difference} b*mu(l/b).
        level = Counter()
        for b in divisors(order):
            left = Counter((d % q, c*pow(d, -1, b) % b) for d in ds)
            right = Counter((t % q, t % b) for t in range(1, 814))
            coeff = b*int(mobius(order//b))
            for r, s in product(range(q), repeat=2):
                level[r, s] += coeff*sum(left[r, u]*right[s, u] for u in range(b))
        # Independent check from the gcd of the original product difference.
        ram = {g: prod((p-1 if g % p == 0 else -1) for p in factorint(order))
               for g in divisors(order)}
        actual = Counter()
        for d in ds:
            for t in range(1, 814):
                actual[d % q, t % q] += ram[gcd(d*t-c, order)]
        assert level == actual
        recovered.update(level)
    assert recovered == Counter({k: m*v for k, v in direct.items()})
    print("CRT progression pairs", sum(direct.values()))


if __name__ == "__main__":
    small_examples()
    weight_test()
    pole_test()
    fourier_test()
