"""Check a pre-sieve Jacobi label against exact quadratic-sieve dependencies."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from math import gcd, isqrt, prod

from gmpy2 import is_prime, jacobi, next_prime


def row_sign(x, n):
    return int(jacobi(x, n)) * (-1 if n % 8 == 5 and x % 2 else 1)


def make_prime(bits, index, side, residue):
    key = f'qs-split-sign-v1/{bits}/{index}/{side}/{residue}'.encode()
    start = 3 * (1 << (bits - 2))
    seed = int.from_bytes(sha256(key).digest(), 'big') % (1 << (bits - 2))
    p = start + seed
    p += (residue - p) % 8
    while not is_prime(p):
        p += 8
    return p


def smooth_rows(n, radius=4096, limit=401):
    assert n % 4 == 1 and isqrt(n)**2 != n
    lo = isqrt(n) - radius
    xs = list(range(lo, lo + 2*radius+1))
    # All labels are computed before factoring any sieve value.
    signs = [row_sign(x, n) for x in xs]
    norms = [x*x-n for x in xs]
    cofactors = list(map(abs, norms))
    flags = [int(v < 0) for v in norms]
    p = 1
    column = 0
    while (p := int(next_prime(p))) <= limit:
        column += 1
        for offset in range(p):
            if (lo+offset)**2 % p != n % p:
                continue
            for i in range(offset, len(xs), p):
                exponent = 0
                while cofactors[i] % p == 0:
                    cofactors[i] //= p
                    exponent += 1
                flags[i] |= (exponent % 2) << column
    return [(x, norm, word, sign) for x,norm,word,sign,cofactor in
            zip(xs,norms,flags,signs,cofactors,strict=True) if cofactor == 1 and sign]


def verify(rows, trace, n):
    selected = [rows[i] for i in range(len(rows)) if trace >> i & 1]
    norm = prod(row[1] for row in selected)
    y = isqrt(norm)
    assert y*y == norm
    x = prod(row[0] for row in selected) % n
    y %= n
    assert gcd(x*y,n) == 1 and (x*x-y*y) % n == 0
    d = gcd(x-y,n)
    return prod(row[3] for row in selected), 1 < d < n


def case(n):
    rows = smooth_rows(n)
    basis = {}
    kernel = []
    by_core = defaultdict(list)
    for i, (_, _, word, _) in enumerate(rows):
        by_core[word].append(i)
        trace = 1 << i
        while word and word.bit_length() in basis:
            v, u = basis[word.bit_length()]
            word ^= v
            trace ^= u
        if word:
            basis[word.bit_length()] = word, trace
        else:
            kernel.append(trace)

    def counts(traces):
        tally = {'positive_trivial':0, 'positive_split':0, 'negative_trivial':0, 'negative_split':0}
        for trace in traces:
            label, split = verify(rows, trace, n)
            key = ('negative' if label == -1 else 'positive') + ('_split' if split else '_trivial')
            tally[key] += 1
        return tally

    pairs = (1 << i | 1 << j for group in by_core.values()
             for k,i in enumerate(group) for j in group[:k])
    mixtures = [0]
    for trace in kernel[:8]:
        mixtures += [s ^ trace for s in mixtures]
    return dict(n=n, rows=len(rows), rank=len(basis), independent=counts(kernel),
                first_eight_span=counts(mixtures[1:]), equal_core_pairs=counts(pairs))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--instances', type=int, default=8, help='per prime-residue pattern')
    args = parser.parse_args()
    # Matching square classes from different modular roots split 77.
    assert 10**2 - 77 == 23 and 13**2 - 77 == 23*2**2
    assert row_sign(10,77) == 1 and row_sign(13,77) == -1
    assert gcd(10*13 - 23*2,77) == 7
    # Moving the first solution by 24 + 5*sqrt(23) preserves its modular root.
    assert 24**2 - 23*5**2 == 1 and 355**2 - 23*74**2 == 77
    assert 355 * pow(74,-1,77) % 77 == 10
    for first, second in [(3,3), (3,7), (7,7), (1,1), (1,5), (5,5)]:
        for i in range(args.instances):
            half_bits = (18, 22)[i % 2]
            p = make_prime(half_bits,i,0,first)
            q = make_prime(half_bits,i,1,second)
            assert p != q
            record = case(p*q)
            for name in ('independent','first_eight_span','equal_core_pairs'):
                counts = record[name]
                assert counts['negative_trivial'] == 0
                if first % 4 == 3:
                    assert counts['positive_split'] == 0
                else:
                    assert counts['negative_split'] == 0
            print(json.dumps(dict(prime_classes=[first,second],index=i,**record)),flush=True)
