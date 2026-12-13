"""Private primes, replacement kernels and fixed-anchor RSA exclusions."""
from functools import cache
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path

from sympy import factorint, primerange

from check_rsa import inputs

ROOT = Path(__file__).resolve().parent
ANCHORS = ((1, 2, 3, 4), (75, 80, 96, 120), (195, 234, 780, 2340))
LIMIT = 2**80


@cache
def prove_prime(p):
    """Prove primality recursively by exhibiting an element of order p-1."""
    if p == 2:
        return
    assert p >= 3
    parts = {int(q): int(e) for q, e in factorint(p-1).items()}
    assert all(2 <= q < p and e >= 1 for q, e in parts.items())
    assert prod(q**e for q, e in parts.items()) == p-1
    for q in parts:
        prove_prime(q)
    assert any(pow(a, p-1, p) == 1 and
               all(pow(a, (p-1)//q, p) != 1 for q in parts)
               for a in range(2, min(512, p)))


def completions(n, anchors, primes, limit):
    """Cover all positive fifth labels by CRT, then check the survivors."""
    x = isqrt(n)
    base = prod((x+i)**2-n for i in anchors)
    mod, classes = 1, [0]
    for p in primes:
        prove_prime(p)
        assert mod % p
        v, e = base, 0
        while v % p == 0:
            v //= p
            e += 1
        assert e % 2
        i = next(i for i in anchors if ((x+i)**2-n) % p == 0)
        roots = {i % p, (-2*x-i) % p}
        inv = pow(mod, -1, p)
        classes = [r + mod*((s-r)*inv % p) for r in classes for s in roots]
        mod *= p
    assert len(classes) == len(set(classes)) and all(0 <= r < mod for r in classes)
    # Optional acceleration. Even composite auxiliary moduli would be safe.
    filters = []
    for q in primerange(3, 160):
        if base % q:
            squares = {t*t % q for t in range(q)}
            allowed = [base*((x+t)**2-n) % q in squares for t in range(q)]
            filters.append((q, allowed))
    candidates, hits = 0, []
    for r in classes:
        values = range(r or mod, limit+1, mod)
        candidates += len(values)
        for u in values:
            for q, allowed in filters:
                if not allowed[u % q]:
                    break
            else:
                z = base*((x+u)**2-n)
                if u not in anchors and isqrt(z)**2 == z:
                    hits.append(u)
    return candidates, sorted(hits)


def rsa():
    numbers = inputs()
    hints = {}
    for line in (ROOT/"anchor-primes.txt").read_text().splitlines():
        label, j, *ps = map(int, line.split())
        assert (label, j) not in hints
        hints[label, j] = ps
    assert set(hints) == {(l, j) for l in numbers for j in range(len(ANCHORS))}
    # This file must be reproduced separately by the C++ window checker.
    window = (ROOT/"private-window.txt").read_text().splitlines()
    assert len(window) == len(numbers)
    print("RSA label, forced square-root exponent, CRT counts by anchor set, hits")
    for (label, n), line in zip(numbers.items(), window):
        key, radius, covered, bits = map(int, line.split())
        assert label == key and radius == 65536 and covered == 2*radius+1
        top = 2*isqrt(n)*LIMIT + LIMIT**2
        exponent = (4*(bits-1)-(top-1).bit_length())//8
        assert exponent >= 0 and top*2**(8*exponent) <= 2**(4*(bits-1))
        counts = []
        for j, anchors in enumerate(ANCHORS):
            count, hits = completions(n, anchors, hints[label, j], LIMIT)
            assert not hits
            counts.append(count)
        print(label, exponent, *counts, 0)


@cache
def sf(v):
    assert v > 0
    return prod(int(p) for p, e in factorint(v).items() if e % 2)


def private(values):
    """Compare removal by gcd with independent trial factorisation."""
    total = prod(values)
    bits = []
    for r in values:
        v, other = r, total//r
        while (g := gcd(v, other)) > 1:
            v //= g
        assert v == prod(int(p)**e for p, e in factorint(r).items() if other % p)
        bits.append(isqrt(v)**2 != v)
    return bits


def square(z):
    return isqrt(z)**2 == z


def small():
    assert private([8, 6, 25, 77, 4]) == [False, True, False, True, False]
    for n, j, expected in [(3154452682729, 1, 150), (59898002389919329, 2, 3380)]:
        x, a = isqrt(n), ANCHORS[j]
        base = prod((x+i)**2-n for i in a)
        primes = [int(p) for p, e in factorint(base).items() if e % 2]
        _, hits = completions(n, a, primes, expected)
        direct = [u for u in range(1, expected+1) if u not in a and
                  square(base*((x+u)**2-n))]
        assert hits == direct and expected in hits
        print("positive completion control", n, hits)
    # A deliberate collision. R(4)/c(4) = R(5)/c(5) with i=3, j=8.
    r = {i: (1+i)**2-3 for i in (3, 8, 4, 5)}
    assert r[4]*(-6) == r[5]*(-4) and prod(r.values()) == 858**2
    supports = cuts = overlaps = singles = 0
    labels = tuple(range(1, 13))
    for n in range(80, 1601):
        x = isqrt(n)
        rows = {i: (x+i)**2-n for i in labels}
        out = dict(zip(labels, private(list(rows.values()))))
        active = [i for i in labels if not out[i]]
        for S in combinations(labels, 5):
            total = prod(rows[i] for i in S)
            if isqrt(total)**2 != total:
                continue
            assert all(i in active for i in S)
            if any(sf(rows[i]) == 1 for i in S) or len({sf(rows[i]) for i in S}) != 5:
                continue
            supports += 1
            delta = prod(k-i for i, k in combinations(S, 2))
            for size in (1, 2):
                for subset in combinations(S, size):
                    kernel = sf(prod(rows[i] for i in subset))
                    for count in (1, 2):
                        for extra in combinations(sorted(set(labels)-set(S)), count):
                            z = kernel*prod(rows[v] for v in extra)
                            if isqrt(z)**2 == z:
                                overlaps += 1
                                assert delta*prod(v-i for v in extra for i in S) % kernel == 0
                                if count == 1:
                                    singles += 1
                    if size == 1:
                        continue
                    cuts += 1
                    i, j = subset
                    d = gcd(sf(rows[i]), sf(rows[j]))
                    a, b = sf(rows[i])//d, sf(rows[j])//d
                    assert a*b == kernel and gcd(a, b) == 1
                    m, t = isqrt(rows[i]//(d*a)), isqrt(rows[j]//(d*b))
                    rest = sorted(set(S)-set(subset))
                    c = {h: (h-i)*(h-j) for h in rest}
                    slopes = {h: (j-h)*a*m*m+(h-i)*b*t*t for h in rest}
                    for h in rest:
                        assert slopes[h] and (j-i)*(rows[h]-c[h]) == d*slopes[h]
                    for h, k in combinations(rest, 2):
                        assert slopes[h]*c[k] != slopes[k]*c[h]
                        assert rows[h]*c[k] != rows[k]*c[h]
    assert supports and singles and overlaps > singles
    print("minimal supports, pair cuts, overlaps, one outside",
          supports, cuts, overlaps, singles)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    small()
    rsa()
