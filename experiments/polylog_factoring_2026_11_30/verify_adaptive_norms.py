"""Independently reconstruct every saved point and check the factor-informed control."""
from collections import defaultdict
import json
from math import gcd, isqrt
from pathlib import Path
import sys

from sympy import divisors, factorint

from check_adaptive_norms import FIXED, cohort, scan, seeds


def all_points(n, d, fixed):
    for k in range(1, 33):
        if fixed:
            bound = min(64*d, isqrt(k*n-d))
            for residue in range(1, d+1):
                if (residue*residue-k*n) % d:
                    continue
                for x in range(residue, bound+1, d):
                    y2 = (k*n-x*x)//d
                    y = isqrt(y2)
                    if y*y == y2:
                        yield k, x, y
        else:
            for y in range(1, isqrt((k*n-1)//d)+1):
                x2 = k*n-d*y*y
                x = isqrt(x2)
                if x*x == x2:
                    yield k, x, y


def verify_label(n, label):
    d, a = label['d'], label['a']
    if a is not None:
        assert a*a+d == n
        common = gcd(a, n)
        if common != 1:
            assert 1 < common < n and label['seed_factor'] == common
            assert label['root_queries'] == label['square_tests'] == 0
            assert not label['points'] and not label['coordinate_factors'] and label['first_k'] is None
            return
    assert label['root_queries'] == 32 and label['seed_factor'] is None
    expected = []
    direct = []
    for k, x, y in all_points(n, d, a is None):
        factors = sorted(g for g in {gcd(x, n), gcd(y, n)} if 1 < g < n)
        if factors:
            direct.append([k, x, y, factors])
        if gcd(x, y) == gcd(x*y, n) == 1:
            r = x*pow(y, -1, n) % n
            expected.append([k, x, y, min(r, n-r)])
    assert sorted(direct) == sorted(label['coordinate_factors'])
    assert sorted(expected) == sorted(label['points'])
    seen = set() if a is None else {min(a, n-a)}
    first = None
    for k, x, y, r in sorted(expected):
        seen.add(r)
        if len(seen) > 1 and first is None:
            first = k
    assert first == label['first_k']
    if first:
        f = label['factor']
        assert 1 < f < n and n % f == 0


def productive_deep_seeds(n, p, q):
    """Use the known factors only for a post-search census of all deep seeds."""
    result = set()
    limit = isqrt(n)//2
    for k in range(1, 33):
        for y in range(1, isqrt((k*n-1)//(n-limit*limit))+1):
            m = k-y*y
            if not m:
                continue
            for r, s in ((p, q), (q, p)):
                for v in divisors(abs(m)):
                    # x+ay is positive, so its cofactor v must be positive.
                    u = m//v
                    diff = v*s-u*r
                    if diff % (2*y) or (v*s+u*r) % 2:
                        continue
                    a, x = diff//(2*y), (v*s+u*r)//2
                    if not (1 <= a <= limit and x > 0):
                        continue
                    if gcd(x, y) != 1 or gcd(a*x*y, n) != 1:
                        continue
                    assert x*x+(n-a*a)*y*y == k*n
                    if 1 < gcd(x-a*y, n) < n:
                        result.add(a)
    return result


def verify(path):
    rows = [json.loads(line) for line in Path(path).read_text().splitlines()]
    assert [(r['bits'], r['index'], r['n']) for r in rows] == list(cohort())
    count = 0
    census = defaultdict(list)
    for row in rows:
        n = row['n']
        for arm, aa in seeds(n):
            assert aa == [label['a'] for label in row['arms'][arm]]
        assert [label['d'] for label in row['arms']['fixed']] == list(FIXED)
        for labels in row['arms'].values():
            for label in labels:
                verify_label(n, label)
                count += 1
        p, q = sorted(factorint(n))
        assert n == p*q
        deep = productive_deep_seeds(n, p, q)
        deep_labels = row['arms']['deep']
        assert {l['a'] for l in deep_labels if l['first_k']} == deep.intersection(l['a'] for l in deep_labels)
        census[row['bits']].append((len(deep), isqrt(n)//2))
        a, x = (q-p)//2, (q+p)//2
        d = n - a*a
        assert d > 0 and x*x+d == 2*n and gcd(x-a, n) == p
        control = scan(n, d, a)
        assert control['first_k'] in (1, 2)
        assert [2, x, 1, min(x, n-x)] in control['points']
    for bits, counts in census.items():
        print(bits, 'productive deep seeds', sum(t for t, _ in counts), 'out of', sum(n for _, n in counts),
              'per input', min(t for t, _ in counts), max(t for t, _ in counts))
    print(f'Verified {count} labels and {len(rows)} factor-informed controls.')


if __name__ == '__main__':
    verify(sys.argv[1])
