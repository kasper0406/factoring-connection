"""Finite audit of the arithmetic-progression proof. Run with Python 3.10+."""
from collections import Counter
from itertools import combinations
from math import gcd, isqrt, prod


def factor(x):
    assert x > 0
    f = Counter()
    p = 2
    while p * p <= x:
        while x % p == 0:
            f[p] += 1
            x //= p
        p += 1 if p == 2 else 2
    if x > 1:
        f[x] += 1
    return f


def one_leaf(n0, q, length, b, counts):
    # All choices use only leaf data. Force a nontrivial progression content
    # when q is coprime to the residue, then include a deliberately shared factor.
    u = b + 1 + n0 % 7
    k = ((u*u * pow(n0, -1, q)) % q or q) if gcd(n0, q) == 1 else 1
    rows = [(u*u, k), (4*(u+1)**2, 4), ((u+2)**2, 1),
            ((u+3)**2, 1), ((u+4)**2, 1)]
    ds = [prod(abs(a*l-c*k) for j, (c, l) in enumerate(rows) if i != j)
          for i, (a, k) in enumerate(rows)]
    assert all(ds)
    data = []
    for i, (a, k) in enumerate(rows):
        g = gcd(a - k*n0, k*q)
        B, h = (a - k*n0)//g, k*q//g
        assert gcd(B, h) == 1
        counts["contents_above_one"] += g > 1
        # The finite threshold only selects which proof branch to test.
        Y = 3
        for sign in (-1, 1):
            for d in range(1, length//Y + 1):
                if gcd(d, h) > 1:
                    continue
                roots = [r for r in range(h) if (sign*d*r*r-B) % h == 0]
                assert len(roots) <= 2**(len(factor(h))+1)
                counts["root_checks"] += 1
        data.append((g, B, h, g*ds[i]))

    counts["leaves"] += 1
    for t in range(length):
        n = n0 + t*q
        vals = [a-k*n for a, k in rows]
        odd_sets, cert = [], []
        assert all(vals)
        for v, (g, B, h, S) in zip(vals, data):
            assert v == g*(B-h*t)
            f = factor(abs(B-h*t))
            odd = {p for p, e in f.items() if e%2}
            full = {p for p, e in factor(abs(v)).items() if e%2}
            odd_sets.append(full)
            witnesses = {p for p in odd if S%p}
            cert.append(bool(witnesses))
            for p in witnesses:
                assert p in full and sum(z%p == 0 for z in vals) == 1
            if witnesses:
                continue
            d = prod(odd)
            assert S % d == 0 and isqrt(abs(B-h*t)//d)**2 * d == abs(B-h*t)
            if any(p > Y for p in odd):
                counts["large_shared"] += 1
            elif d <= length//Y:
                counts["small_kernel"] += 1
                r = isqrt(abs(B-h*t)//d)
                assert ((1 if v>0 else -1)*d*r*r-B)%h == 0
            else:
                counts["truncated"] += 1
                divisor = 1
                for p in sorted(odd):
                    divisor *= p
                    if divisor*Y > length:
                        break
                assert divisor <= length < Y*divisor and v%divisor == 0
        counts["inputs"] += 1
        counts["fully_certified"] += all(cert)
        for width in range(1, len(rows)+1):
            for ids in combinations(range(len(rows)), width):
                a = prod(vals[i] for i in ids)
                parity = set()
                for i in ids:
                    parity ^= odd_sets[i]
                assert (isqrt(abs(a))**2 == abs(a)) == (not parity)
                if not parity:
                    counts["absolute_square_subsets"] += 1
                    assert not any(cert[i] for i in ids)


def main():
    counts = Counter()
    for b in range(60, 120):
        # The first response N mod 3 selects the second modulus adaptively.
        leaves = {}
        for n in range(b*b, (b+1)**2):
            q = (12, 21, 30)[n%3]
            leaves.setdefault((q, n%q), []).append(n)
        for (q, residue), ns in leaves.items():
            assert ns == list(range(ns[0], ns[-1]+1, q))
            one_leaf(ns[0], q, len(ns), b, counts)
    assert counts["inputs"] == 120**2 - 60**2
    for key in ["contents_above_one", "large_shared", "small_kernel",
                "truncated", "fully_certified", "absolute_square_subsets"]:
        assert counts[key]
    for key in sorted(counts):
        print(key, counts[key])


if __name__ == "__main__":
    main()
