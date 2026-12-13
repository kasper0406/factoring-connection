"""Check fourth-square.md with binomial expansions and exact integer roots."""
from itertools import combinations
from math import comb, gcd, isqrt, prod
from pathlib import Path
import sys

from sympy import Poly, Symbol
from check_rsa import inputs

ROOT = Path(__file__).resolve().parent
W = 2**16
B = 2**80 + W
SPECS = [(0, 1, 2), (0, 1, 3), (1, 2, 6), (1, 3, 8)]


def has_root(p, bound):
    """Test exactly for 1 <= |t| <= bound, without modular root filters."""
    while p and p[-1] == 0:
        p = p[:-1]
    if len(p) <= 1:
        return not p
    if len(p) == 2:
        return p[0] % p[1] == 0 and 1 <= abs(p[0] // p[1]) <= bound
    if len(p) == 3:
        d = p[1]**2 - 4*p[0]*p[2]
        if d < 0 or isqrt(d)**2 != d:
            return False
        return any(z % (2*p[2]) == 0 and 1 <= abs(z // (2*p[2])) <= bound
                   for z in (-p[1]-isqrt(d), -p[1]+isqrt(d)))
    f = Poly.from_list(p[::-1], Symbol("t"), domain="ZZ")
    return any(z.is_integer and 1 <= abs(z) <= bound for z in f.ground_roots())


def verify(c, A, q, a, m, p, bound=B):
    assert c > 1 and gcd(c, A) == 1 and 0 <= a <= m and m >= 1 and q >= 0
    for shift, order in [(0, a), (-A, m)]:
        for j in range(order):
            z = sum(comb(k, j)*p[k]*shift**(k-j) for k in range(j, len(p)))
            assert z % c**(order-j) == 0
    norm = sum(abs(z)*bound**j for j, z in enumerate(p))
    assert 0 < (norm*bound**(m-a) << (m*q)) <= c**m
    assert not has_root(p, bound)


def profiles():
    lines = (ROOT / "private-window.txt").read_text().splitlines()
    bits = {int(row.split()[0]): int(row.split()[-1]) for row in lines}
    results = {}
    for row in (ROOT / "fourth-window.txt").read_text().splitlines():
        label, q, *counts = map(int, row.split())
        assert label not in results and len(counts) == len(SPECS)
        assert min(counts) >= 0 and sum(counts) == 2*W+1
        assert q == (150 if label == 1024 else (bits[label]-1)//2-96)
        results[label] = (q, counts)
    numbers = inputs()
    assert set(results) == set(numbers) == set(bits)
    # The signed extension has the same ceil(log_2 M) on all these inputs.
    H = B-W
    for n in numbers.values():
        x = isqrt(n)
        M = 2*x*H+H**2
        assert (M-1).bit_length() == (M+2*x-1).bit_length()
    return results


def audit(label, parts, polys):
    n = inputs()[label]
    x = isqrt(n)
    q, counts = profiles()[label]
    observed = [0]*len(SPECS)
    with (parts / str(label)).open() as f, (polys / f"{label}.polys").open() as h:
        for i in range(-W, W+1):
            j, t = map(int, next(f).split())
            k, a, m, *p = map(int, next(h).split())
            assert i == j == k and t > 0
            c, rem = divmod(abs((x+i)**2-n), t)
            assert rem == 0
            verify(c, 2*(x+i), q, a, m, p)
            observed[SPECS.index((a, m, len(p)))] += 1
        assert not f.read().strip() and not h.read().strip()
    assert observed == counts
    print(label, sum(observed), q)


def examples():
    # Reconstruct C at two actual anchors from scratch. Repeated gcd removes
    # every power of every prime that appears anywhere else in the window.
    n = inputs()[1024]
    x = isqrt(n)
    seen = set()
    for line in (ROOT / "fourth-examples.txt").read_text().splitlines():
        i, a, m, *p = map(int, line.split())
        assert -W <= i <= W and i not in seen
        seen.add(i)
        c = abs((x+i)**2-n)
        for j in range(-W, W+1):
            if i != j:
                r = (x+j)**2-n
                while (g := gcd(c, r)) > 1:
                    c //= g
        verify(c, 2*(x+i), 150, a, m, p)
        print("RSA-1024 example", i, c.bit_length(), len(p)-1)
    assert len(seen) == profiles()[1024][1][-1] == 2


def small():
    assert has_root([0, 0, 0], 7) and has_root([-7, 1], 7)
    assert has_root([7, 1], 7) and has_root([12, 7, 1], 7)
    assert has_root([6, -5, 1], 7) and has_root([0, 6, -5, 1], 7)
    assert not has_root([0, 1, 0], 7) and not has_root([8, -1], 7)
    # Here e=5, f=7 and the remaining cofactor is exactly 13^2 at t=5.
    c, A, bound = 5*7*13**2, 23, 5
    verify(c, A, 5, 0, 1, [A, 1], bound)
    assert gcd(c, bound*(bound+A)) == 35
    # Mixed multiplicities. Check the divisibility directly, including gcds
    # that are non-squarefree and use both linear factors.
    checks = mixed = 0
    for c in range(2, 72):
        for A in range(1, 32):
            if gcd(c, A) != 1:
                continue
            for t in range(1, 33):
                e, f = gcd(c, t), gcd(c, t+A)
                g = gcd(c, t*(t+A))
                assert g == e*f and gcd(e, f) == 1
                z = t*(t+A)**2 - c*t*(t+A) + c**2
                assert z % (e*f*f) == 0 and t*z % g**2 == 0
                mixed += int(e > 1 and f > 1 and any(g % (p*p) == 0 for p in (2, 3, 5, 7)))
                checks += 1
    assert mixed > 0
    print("small cases", checks, "mixed with repeated prime", mixed)


def list_bound():
    # Compare the two residue classes on every pair, also for prime powers.
    checks = blocks = 0
    for c in (8, 15, 25, 45, 72, 105, 441, 1001):
        for A in range(1, 70):
            if gcd(A, c) != 1:
                continue
            for t, u in combinations(range(1, 34), 2):
                shared = gcd(c, t, u) * gcd(c, t+A, u+A)
                assert (u-t) % shared == 0
                common = gcd(c, t*(t+A), u*(u+A))
                assert (t*u*(u-t)) % common == 0
                checks += 1
            def overlap(t):
                return gcd(c, t*(t+A))

            for a, m, n in SPECS:
                # Use the largest observed overlaps in this interval.
                ts = sorted(range(1, 34), key=overlap, reverse=True)[:n]
                delta = prod(abs(u-t) for t, u in combinations(ts, 2))
                cost = comb(a+1, 2) + comb(m+1, 2)
                multiple = c**cost * delta * prod(ts)**(m-a)
                assert multiple % (prod(map(overlap, ts))**m) == 0
                blocks += 1
    c, q = 2**419, 150
    a, m, n = SPECS[-1]
    cost = comb(a+1, 2) + comb(m+1, 2)
    limit = c**(n*m-cost)
    size = (B**(n*(m-a)) << (q*n*m))
    assert size*B**comb(n, 2) < limit
    assert B % 2 == 0 and n % 2 == 0
    lll = n**(n//2) * 2**(n*(n-1)//4)
    assert size*lll*(B//2)**comb(n, 2) < limit
    # Some inputs really do need an exception, for example t=1 here.
    assert gcd(c, 1*(1+(c-1))) == c
    print("pairs", checks, "blocks", blocks, "RSA-1024 list bound", n-1)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    if len(sys.argv) == 4:
        audit(int(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]))
    elif len(sys.argv) == 1:
        small()
        list_bound()
        examples()
        data = profiles()
        print("recorded windows", len(data), "rows", sum(sum(c) for q, c in data.values()))
        for label in (280, 1024, 1536, 2048):
            print(label, data[label][0], *data[label][1])
    else:
        raise SystemExit("usage: check_fourth.py [LABEL SHARED_DIR POLY_DIR]")
