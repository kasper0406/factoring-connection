"""Bounds on simultaneous large square divisors. Run with assertions enabled."""
from collections import defaultdict
from functools import lru_cache
from heapq import heappush, heapreplace
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path
import sys

from sympy import factorint
from check_rsa import inputs

ROOT = Path(__file__).resolve().parent
W = 2**16
H = 2**80
CAP = 12


@lru_cache(None)
def prove_prime(p):
    assert p >= 2
    assert all(p % d for d in range(2, isqrt(p)+1))


@lru_cache(200000)
def odd_primes(t):
    assert t >= 1
    factors = [(int(p), int(e)) for p, e in factorint(t).items()]
    assert prod(p**e for p, e in factors) == t
    for p, e in factors:
        assert e >= 1
        prove_prime(p)
    return tuple(p for p, e in factors if e % 2)


def lower_bounds(private, public, cap):
    """Lower bounds for each marked count among any four distinct vertices."""
    assert len(private) == len(public) >= 4
    buckets = defaultdict(list)
    for i, primes in enumerate(public):
        for p in primes:
            buckets[p].append(i)
    adj = [set() for _ in private]
    weight = [1]*len(private)
    for p, vertices in buckets.items():
        if len(vertices) <= cap:
            for i in vertices:
                weight[i] *= p
                adj[i].update(vertices)
    for i, nb in enumerate(adj):
        nb.discard(i)

    # Keep the smallest floor(4/s) scores for distinct connected s-sets
    # at each marked count. Different sets can have equal scores.
    heaps = defaultdict(list)
    counts = [0]*5

    def visit(nodes, candidates, forbidden, parity):
        size = len(nodes)
        counts[size] += 1
        score = parity
        for marks, c in enumerate(sorted(private[i] for i in nodes), 1):
            score *= c
            heap = heaps[size, marks]
            if len(heap) < 4//size:
                heappush(heap, -score)
            elif score < -heap[0]:
                heapreplace(heap, -score)

        if size == 4:
            return
        # The root is least. Each sibling forbids previous choices, so a
        # connected set has just one branch, even when it contains a cycle.
        excluded = forbidden.copy()
        for v in candidates:
            excluded.add(v)
            new = set()
            if size < 3:
                new = candidates | {w for w in adj[v] if w > nodes[0]}
                new.difference_update(excluded)
            p = weight[v]
            visit(nodes+(v,), new, excluded, parity*p//gcd(parity, p)**2)

    for i, nb in enumerate(adj):
        visit((i,), {v for v in nb if v > i}, set(), weight[i])

    # Each retained score may be used once. Ignore disjointness and allow
    # unused vertices to be unmarked singletons with score 1.
    best = {(0, 0): 1}
    for (size, marks), heap in heaps.items():
        for neg in heap:
            for (n, j), v in list(best.items()):
                if n+size <= 4:
                    key = n+size, j+marks
                    q = -v*neg
                    best[key] = min(best.get(key, q), q)
    return [min(v for (_, j), v in best.items() if j == k) for k in (2, 3, 4)], counts


def profile(label, directory):
    n = inputs()[label]
    x = isqrt(n)
    private, public = [], []
    with (Path(directory)/str(label)).open() as f:
        for i in range(-W, W+1):
            key, t = map(int, next(f).split())
            assert key == i and t > 0
            c, rem = divmod(abs((x+i)**2-n), t)
            assert not rem and gcd(c, t) == 1 and isqrt(c)**2 != c
            private.append(c)
            public.append(odd_primes(t))
        assert not f.read()
    vals, counts = lower_bounds(private, public, CAP)
    print(label, min(private).bit_length(), *(v.bit_length()-1 for v in vals), *counts[2:])


def thresholds(n, logs, floor_log=32, h=H):
    top = 2*isqrt(n)*h+h*h
    exponents = []
    for k, bits in zip((2, 3, 4), logs):
        total = bits+(4-k)*floor_log
        q = (total-(top-1).bit_length())//k
        assert q > 0 and top*2**(k*q) <= 2**total
        exponents.append(q)
    return exponents


def rarity(bits, q, radius=W):
    """Denominator exponent for a fraction of all bits-bit integers."""
    y = 2**((bits+1)//2)
    assert radius < isqrt(2**(bits-1))
    dmax = isqrt(4*radius*y)
    pairs = (2*radius+1)*2*radius
    num = pairs*dmax.bit_length()*(8*y*y+4*y*radius*2**q)
    den = 2**(bits-1+q)
    e = den.bit_length()-num.bit_length()
    if e >= 0 and (num << e) > den:
        e -= 1
    assert e >= 0 and num*2**e <= den < num*2**(e+1)
    return e


def universal(bits, radius=W, h=H):
    """Count arbitrary four-anchor products, without a private-part hypothesis."""
    y = 2**((bits+1)//2)
    assert radius <= y//2
    r = 4*y*radius
    hd = isqrt(r).bit_length()
    k = (2*radius).bit_length()**2 * isqrt(2*radius).bit_length()
    pairs = (2*radius+1)*2*radius
    top = 2*y*h+h*h
    main = 32*y*y*pairs*hd**2*k
    error = 4*y*radius*pairs*hd*r.bit_length()
    best = None
    for t in range(y.bit_length()-1):
        product = (y//2)**3 * 2**t
        q = ((product//top).bit_length()-1)//12
        if q < 0:
            continue
        assert 2**(12*q)*top <= product
        count = 2*y*2**t + error + (main+2**q-1)//2**q
        candidate = count, t, q
        if best is None or candidate < best:
            best = candidate
    count, t, q = best
    e = bits-1-(count-1).bit_length()
    assert e > 0 and count*2**e <= 2**(bits-1)
    return t, q, e


def semiprime(bits, exponent):
    if bits % 2:
        return "-"
    assert bits >= 128
    m = bits//2
    return exponent - (50*m*m-1).bit_length()


def controls():
    # Test the graph bound against the full parity, including discarded
    # primes, and independently count all connected sets through size four.
    trials = 0
    for seed in range(1, 11):
        a = [i*(seed+3)+seed**2 for i in range(1, 11)]
        public = [odd_primes(t) for t in a]
        private = [101+((3*i+seed)**2 % 43) for i in range(len(a))]
        for cap in (2, 3, 5, 10):
            got, counts = lower_bounds(private, public, cap)
            actual = [None]*3
            counted = [0]*5
            retained = [{p for p in row if sum(p in v for v in public) <= cap}
                        for row in public]
            for size in range(1, 5):
                for s in combinations(range(len(a)), size):
                    seen = {s[0]}
                    for _ in range(size):
                        seen |= {v for v in s if any(retained[v] & retained[w] for w in seen)}
                    counted[size] += len(seen) == size
                    if size == 4:
                        parity = prod(odd_primes(prod(a[i] for i in s)))
                        for k in (2, 3, 4):
                            z = parity*prod(sorted(private[i] for i in s)[:k])
                            actual[k-2] = min(actual[k-2] or z, z)
                            trials += 1
            assert counts == counted and all(x <= y for x, y in zip(got, actual))
    print("graph comparisons", trials)

    # Check the two-row count before summing over square divisors.
    tests = nonempty = 0
    y, w = 64, 4
    for i in range(-w, w+1):
        for j in range(-w, w+1):
            if i == j:
                continue
            pairs = [((x+i)**2-n, (x+j)**2-n) for n in range(y*y//2, y*y)
                     if (x := isqrt(n))**2 != n]
            for e in range(1, 17):
                if gcd(e, 2*(j-i)) != 1:
                    continue
                for d in range(e, 18):
                    hits = sum(r % (d*d) == s % (e*e) == 0 for r, s in pairs)
                    assert hits*d*d*e*e <= 4*y*y + 4*w*y*e*e
                    tests += 1
                    nonempty += hits > 0
    print("two-row counts, nonempty", tests, nonempty)

    # Test the profile-free reduction, allowing repeated shared primes
    # and common factors of the progression step with the modulus.
    checked = nonunits = 0
    for n in range(y*y//2, y*y):
        x = isqrt(n)
        if x*x == n:
            continue
        rows = {i: abs((x+i)**2-n) for i in range(-w, w+1)}
        factors = {i: set(odd_primes(r)) for i, r in rows.items()}
        sf = {i: prod(ps) for i, ps in factors.items()}
        sq = {i: isqrt(r//sf[i]) for i, r in rows.items()}
        z = {}
        for i, j in combinations(rows, 2):
            g = gcd(sf[i], sf[j])
            z[i, j] = sq[i]*sq[j]*g
            assert rows[i] % (sq[i]**2*g) == rows[j] % (sq[j]**2*g) == 0
            b = min(sq[i], sq[j])
            nonunits += gcd(2*(j-i), b*b*g) > 1
        for four in combinations(rows, 4):
            v = prod(rows[i] for i in four)
            a, b, c, d = four
            kernel = prod(factors[a] ^ factors[b] ^ factors[c] ^ factors[d])
            assert prod(z[p] for p in combinations(four, 2))**2 * kernel >= v
            checked += 1
    assert nonunits
    print("four-anchor reductions, nonunit pairs", checked, nonunits)
    checks = 0
    for w in range(1, 30):
        for b in range(1, 22):
            for g in range(1, 15):
                exact = sum(2*(2*w+1-r)*gcd(2*r, b*b*g) for r in range(1, 2*w+1))
                count = sum(1 for a in range(1, min(g, 2*w)+1) if g % a == 0
                            for d in range(1, 2*w//a+1) if b*b % d == 0)
                assert exact <= 4*(2*w+1)*2*w*count
                checks += 1
    print("averaged gcd inequalities", checks)


def report():
    # The GMP run, character screen and graph enumeration are separate.
    data = (ROOT/"square-profile.txt").read_text().splitlines()
    old = (ROOT/"private-window.txt").read_text().splitlines()
    assert len(data) == len(old) == len(inputs())
    floor_check = (ROOT/"kernel-floor.txt").read_text().split()
    assert floor_check == ["rows", str(len(data)*(2*W+1)), "primes", "203273679",
                           "matching", "primes", "0"]
    print("RSA label | 3, 2, 1 square exponents | pair rarity (all, semiprimes) | t q | universal (all, semiprimes)")
    for (label, n), line, before in zip(inputs().items(), data, old):
        k, b, f2, f3, f4, pairs, triples, quads = map(int, line.split())
        assert [k, W, 2*W+1, b] == list(map(int, before.split())) and k == label
        assert min(pairs, triples, quads) > 0
        qs = thresholds(n, [f2, f3, f4])
        assert qs == sorted(qs)
        bits = n.bit_length()
        e = rarity(bits, qs[-1])
        t, q, u = universal(bits)
        print(label, *qs, e, semiprime(bits, e), t, q, u, semiprime(bits, u))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    if len(sys.argv) == 4 and sys.argv[1] == "--profile":
        profile(int(sys.argv[2]), sys.argv[3])
    elif len(sys.argv) == 1:
        controls()
        report()
    else:
        raise SystemExit("run without arguments or with --profile LABEL DIRECTORY")
