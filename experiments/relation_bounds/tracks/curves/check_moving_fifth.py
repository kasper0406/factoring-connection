"""Exact controls for moving-fifth.md. No floating-point phases."""
from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt, prod

from sympy import factorint, primerange
from sympy.ntheory.modular import crt


def frequencies():
    # Fixed offsets i,j,l,a. Last entry of ps corresponds to the moving label.
    i, j, l, a = 1, 2, 4, 6
    c = (j-i)*(l-i)
    groups = [(7, 11, 13, 17), (11, 13, 17, 19), (17, 19, 23, 29)]
    possible_m = Counter(prod(v) for v in product(*groups) if len(set(v)) == 3)
    d, k, t = 31, 5, 3
    total = 0
    slopes = Counter()
    for q in primerange(7, 44):
        if q == d:
            continue
        direct = Counter()
        for ps in product(*groups):
            m = prod(ps)
            if len(set(ps+(d, q))) != 5 or (k*d*m-c) % q:
                continue
            b = -t*pow(q*m, -1, d) % d
            direct[b] += 1
            phases = []
            for u in (8, 9, 15, 30):
                primes = ps+(d,)
                vals = [(j+l-i-s)*pow(q, -1, p) % p
                        for s, p in zip((j, l, a, u), primes)]
                y, mod = map(int, crt(primes, vals))
                assert mod == d*m
                phases.append((t*y-b*u*m) % mod)
            assert len(set(phases)) == 1
        # Recover the same histogram from two congruences on m.
        inverse = Counter()
        for b in range(1, d):
            res, step = map(int, crt([q, d], [c*pow(k*d, -1, q) % q,
                                              -t*pow(q*b, -1, d) % d]))
            inverse[b] = sum(possible_m[m] for m in range(res, max(possible_m)+1, step))
        assert direct == inverse
        total += sum(direct.values())
        slopes.update(direct)
    assert total > 0 and len(slopes) > 1
    # Character orthogonality using the exact sum of d-th roots of unity.
    pairs = sum(m*n*(d if b == v else 0)
                for b, m in slopes.items() for v, n in slopes.items())
    assert pairs == d*sum(m*m for m in slopes.values())
    print("projected tuples, occupied slopes, largest multiplicity",
          total, len(slopes), max(slopes.values()))


def witnesses():
    # Four anchors and one moving label. Compare against direct square tests.
    fixed = (1, 2, 3, 4)
    delta = 2*prod(v-u for u, v in combinations(fixed, 2))
    hits = collisions = unique = 0
    groups = Counter()
    for n in range(40**2, 2*160**2):
        x = isqrt(n)
        base = [(x+s)**2-n for s in fixed]
        if any(isqrt(z)**2 == z for z in base):
            continue
        if any(isqrt(y*z)**2 == y*z for y, z in combinations(base, 2)):
            continue
        f = prod(base)
        for u in range(5, min(80, isqrt(n//2))+1):
            last = (x+u)**2-n
            if isqrt(f*last)**2 != f*last:
                continue
            if isqrt(last)**2 == last or any(isqrt(y*last)**2 == y*last for y in base):
                continue
            hits += 1
            rows = dict(zip(fixed+(u,), base+[last]))
            # Check minimality independently, including triples and quadruples.
            for size in range(1, 5):
                for sub in combinations(rows.values(), size):
                    z = prod(sub)
                    assert isqrt(z)**2 != z
            kernels = {s: prod(int(p) for p, e in factorint(r).items()
                               if delta % p and e % 2) for s, r in rows.items()}
            edge = {(v, w): gcd(kernels[v], kernels[w])
                    for v, w in combinations(rows, 2)}
            for s in rows:
                assert prod(g for e, g in edge.items() if s in e) == kernels[s]
            if any(gcd(edge[v, u], u-v) > 1 for v in fixed):
                collisions += 1
            G = prod(edge[e] for e in combinations(fixed, 2))
            assert prod(kernels[v] for v in fixed) == G*G*kernels[u]
            i = min(fixed, key=kernels.get)
            r = rows[i]
            for j, l in combinations(fixed, 2):
                g = edge[j, l]
                diff = r-(j-i)*(l-i)
                assert diff and diff % g == 0 and (2*x+j+l) % g == 0
            key = i, r, tuple(edge[e] for e in combinations(fixed, 2))
            groups[key] += 1
            unique += G > x
    assert hits and collisions and unique
    print("minimal witnesses, moving-label prime collisions, G>x",
          hits, collisions, unique)
    print("distinct internal records", len(groups))


if __name__ == "__main__":
    frequencies()
    witnesses()
