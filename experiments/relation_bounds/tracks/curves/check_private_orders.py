"""Certify three private square parts and two separate one-anchor exclusions."""
from collections import defaultdict
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod
from pathlib import Path

from sympy import Symbol, primerange, resultant
from check_private import prove_prime
from check_rsa import inputs

ROOT = Path(__file__).resolve().parent
W, H = 2**16, 2**80
REMOVED = {
    (280, 12322): (),
    (1024, -51050): (176699, 10574623, 20991053),
    (1024, 34738): (6225449, 12761351, 94697819),
}


def private(n, i):
    """Remove shared primes directly, one neighbouring row at a time."""
    x = isqrt(n)
    assert -W <= i <= W and x*x < n
    c = abs((x+i)**2-n)
    for j in range(-W, W+1):
        if j != i:
            r = (x+j)**2-n
            while (g := gcd(c, r)) > 1:
                c //= g
    return c


def residues(n, k, a, b, primes):
    """Certify every prime divisor of n lies in <n> modulo Q."""
    assert n > 1 and k >= 1 and (k > 1 or a == 0)
    Q = prod(primes)
    M = n**k-1
    assert Q > 1 and M % Q == 0
    classes = [pow(n, j, Q) for j in range(k)]
    assert len(set(classes)) == k
    for q in set(primes):
        prove_prime(q)

    # Arithmetic modulo the monic F = Z^k + a Z + b. All coefficients
    # are ascending. No division in Z/nZ or primality assumption on n.
    def mul(u, v):
        w = [0]*(2*k-1)
        for i, r in enumerate(u):
            for j, s in enumerate(v):
                w[i+j] += r*s
        for j in range(k-2, -1, -1):
            w[j] -= b*w[k+j]
            w[j+1] -= a*w[k+j]
        return [r % n for r in w[:k]]

    one = [1]+[0]*(k-1)
    z = [0, 1]+[0]*(k-2) if k > 1 else [-b % n]

    def power(e):
        v = one
        for bit in bin(e)[2:]:
            v = mul(v, v)
            if bit == "1":
                v = mul(v, z)
        return v

    assert power(M) == one
    assert all((u+a*v+b*w) % n == 0 for u, v, w in zip(power(n*k), power(n), one))
    X = Symbol("X")
    F = X**k+a*X+b
    for q in set(primes):
        rem = power(M//q)
        h = sum(v*X**j for j, v in enumerate(rem))-1
        assert gcd(n, int(resultant(F, h, X))) == 1
    return Q, classes


def combine(mod, classes, Q, choices):
    assert gcd(mod, Q) == 1
    inv = pow(mod, -1, Q)
    merged = [r+mod*((s-r)*inv % Q) for r, s in product(classes, choices)]
    assert len(merged) == len(set(merged))
    assert all(0 <= r < mod*Q for r in merged)
    return mod*Q, merged


def order_floor(n, certs):
    mod, classes = 1, [0]
    for spec in certs:
        Q, choices = residues(n, *spec)
        mod, classes = combine(mod, classes, Q, choices)
    assert classes and all(gcd(r, mod) == 1 for r in classes)
    lower = min(r if r >= 2 else mod+r for r in classes)
    return mod, len(classes), lower


def outside_test(x, i, primes, cofactor):
    """Test the union of outside offsets before doing any order checks."""
    mod, classes = 1, [0]
    for p in primes:
        choices = sorted({i % p, (-2*x-i) % p})
        mod, classes = combine(mod, classes, p, choices)
    acc, count = 1, 0
    for r in classes:
        for u in range(-H+(r+H) % mod, H+1, mod):
            if abs(u) > W:
                acc = acc*(u-i)*(2*x+i+u) % cofactor
                count += 1
    assert gcd(acc, cofactor) == 1
    assert isqrt(cofactor)**2 != cofactor
    return count


def pairs():
    """Count pairs surviving two necessary conditions, without finding certificates."""
    print("Y K pairs common_power_cap residue_cap")
    for Y in (1024, 4096):
        counts = {k: [0, 0, 0] for k in (1, 2, 4)}
        for r, s in combinations(primerange(Y, 2*Y), 2):
            n, U, V = r*s, 1, 1
            for k in range(1, 5):
                common = gcd(r**k-1, s**k-1)
                U = lcm(U, common)
                for j in range(k):
                    h = gcd(n**k-1, r-n**j)
                    assert common % h == 0
                    V = lcm(V, h)
                assert U % V == 0 and U % lcm(*range(1, k+2)) == 0
                if k in counts:
                    counts[k][0] += 1
                    counts[k][1] += int((U+1)**3 > n)
                    counts[k][2] += int((V+1)**3 > n)
        for k, values in counts.items():
            print(Y, k, *values)


def main():
    # A nonsquare composite can pass the cube test. A square needs the
    # separate isqrt check. Equality at the cube threshold is insufficient.
    for n in (15, 27):
        assert order_floor(n, [(1, 0, 1, [2])]) == (2, 1, 3)
    assert 3**3 > 15 and 3**3 == 27
    # 9 is also 1 mod 2 on both prime factors and passes 3**3 > 9.
    assert 3**3 > 9 and isqrt(9)**2 == 9

    certs = defaultdict(list)
    for line in (ROOT / "order-certificates.txt").read_text().splitlines():
        label, i, k, a, b, *ps = map(int, line.split())
        certs[label, i].append((k, a, b, ps))
    assert set(certs) == set(REMOVED)
    numbers = inputs()
    print("label i C_bits cofactor_bits modulus_bits classes lower_bits s_squared outside_count")
    for (label, i), primes in REMOVED.items():
        N = numbers[label]
        c = private(N, i)
        assert len(primes) == len(set(primes))
        for p in primes:
            prove_prime(p)
        n, rem = divmod(c, prod(primes))
        assert rem == 0 and gcd(n, prod(primes)) == 1 and n > 1
        count = outside_test(isqrt(N), i, primes, n) if primes else "-"
        mod, size, lower = order_floor(n, certs[label, i])
        assert lower**3 > n and isqrt(n)**2 != n
        print(label, i, c.bit_length(), n.bit_length(), mod.bit_length(),
              size, lower.bit_length(), 1, count)
    pairs()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run with assertions enabled")
    main()
