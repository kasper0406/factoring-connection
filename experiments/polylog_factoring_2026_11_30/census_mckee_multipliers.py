"""Count useful McKee multipliers before and after the two local square tests."""
from collections import defaultdict
from itertools import count
import json
from math import gcd, isqrt
from pathlib import Path
import sys

from flint import fmpz
from gmpy2 import iroot, jacobi
from sympy import factorint, isprime, primerange
from sympy.ntheory.residue_ntheory import is_quad_residue

from bench_cubic_root_choice import input_number


def cohort():
    for bits in (24, 32, 40, 48):
        used = set()
        for i in count():
            try:
                n = input_number(bits, i, 'mckee-prime-label-v1')
            except AssertionError:
                continue
            if n not in used:
                yield bits, i, n
                used.add(n)
            if len(used) == 8:
                break


def census(n):
    base = isqrt(n-int(iroot(n*n, 3)[0]))
    for offset in range(min(128, base)):
        a = base-offset
        d = n-a*a
        if isprime(d):
            break
    else:
        return dict(offset=None)
    early = gcd(a, n)
    row = dict(a=a, d=d, offset=offset, seed_factor=early if early>1 else None)
    if early > 1:
        return row

    bound = isqrt(4*d//3)
    assert d > bound and d % 2
    one_local = both_local = tests = 0
    points = []
    direct = []
    for k in range(1, bound+1):
        if jacobi(k, d) != 1:
            continue
        one_local += 1
        local = k == 1 or is_quad_residue(-d, k)
        both_local += int(local)
        r = int(fmpz(k).sqrtmod(d))*a % d
        limit = isqrt(k*n-d)
        for start in (r, d-r):
            for x in range(start, limit+1, d):
                tests += 1
                y2 = (k*n-x*x)//d
                y = isqrt(y2)
                if y*y != y2:
                    continue
                factors = sorted(g for g in {gcd(x, n), gcd(y, n)} if 1 < g < n)
                if factors:
                    direct.append([k, x, y, factors])
                if gcd(x, y) == gcd(x*y, n) == 1:
                    assert local
                    if 1 < gcd(x-a*y, n) < n:
                        points.append([k, x, y])
    return dict(**row, bound=bound, one_local=one_local, both_local=both_local,
                tests=tests, points=sorted(points), coordinate_factors=direct)


def verify(rows):
    assert [(r['bits'], r['index'], r['n']) for r in rows] == list(cohort())
    for row in rows:
        n = row['n']
        base = isqrt(n-int(iroot(n*n, 3)[0]))
        off = row['offset']
        failed = min(128, base) if off is None else off
        assert all(not isprime(n-(base-j)**2) for j in range(failed))
        if off is None:
            continue
        a, d = row['a'], row['d']
        assert a == base-off and n == a*a+d and isprime(d)
        if row['seed_factor']:
            assert row['seed_factor'] == gcd(a, n) > 1
            continue
        p, q = sorted(factorint(n))
        assert p*q == n
        # One mixed root is a mod p and -a mod q. Its negative is the other.
        r = (a + p*((-2*a*pow(p, -1, q)) % q)) % n
        bound = isqrt(4*d//3)
        assert bound == row['bound'] and isqrt(bound*n) < n
        # For k<d the local root of -d is a unit at every prime dividing k.
        allowed = bytearray([1])*(bound+1)
        forbidden = [p0 for p0 in primerange(3, bound+1) if pow(-d, (p0-1)//2, p0) != 1]
        if -d % 4 != 1:
            forbidden.append(4)
        if -d % 8 != 1:
            forbidden.append(8)
        for divisor in forbidden:
            allowed[divisor::divisor] = bytes(bound//divisor)
        one = both = 0
        for k in range(1, bound+1):
            if pow(k, (d-1)//2, d) == 1:
                one += 1
                both += allowed[k]
        assert (one, both) == (row['one_local'], row['both_local'])
        points = []
        for y in range(1, isqrt((bound*n-1)//d)+1):
            for x in {r*y % n, -r*y % n}:
                if x == 0 or gcd(x, y) != 1 or gcd(x*y, n) != 1:
                    continue
                k, rem = divmod(x*x+d*y*y, n)
                assert rem == 0
                if k <= bound:
                    points.append([k, x, y])
        assert sorted(points) == row['points'] and len(points) <= 2
        if len(points) == 2:
            oriented = [(k, x if (x-r*y) % n == 0 else -x, y) for k, x, y in points]
            (k1, x1, y1), (k2, x2, y2) = oriented
            assert abs(x1*y2-x2*y1) == n
            dot, rem = divmod(x1*x2+d*y1*y2, n)
            assert rem == 0 and k1*k2 == d+dot*dot


def summarize(rows):
    grouped = defaultdict(list)
    for row in rows:
        grouped[row['bits']].append(row)
    for bits, group in grouped.items():
        ok = [r for r in group if 'points' in r]
        counts = [len({point[0] for point in r['points']}) for r in ok]
        print(bits, 'labels', len(ok), 'pool totals',
              [sum(r[key] for r in ok) for key in ('bound', 'one_local', 'both_local')],
              'productive', counts, 'integer square tests', sum(r['tests'] for r in ok),
              'direct gcd inputs', sum(bool(r.get('seed_factor') or r.get('coordinate_factors')) for r in group))


if __name__ == '__main__':
    if len(sys.argv) == 1:
        for bits, index, n in cohort():
            print(json.dumps(dict(n=n, bits=bits, index=index, **census(n))), flush=True)
    else:
        rows = [json.loads(line) for line in Path(sys.argv[1]).read_text().splitlines()]
        verify(rows)
        summarize(rows)
