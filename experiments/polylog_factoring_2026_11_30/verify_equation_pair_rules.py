"""Independently re-factor sieve values on a subset and validate all saved factors."""

import argparse
from collections import Counter, defaultdict
import json
from math import gcd, isqrt, prod
from pathlib import Path
from statistics import median

from flint import fmpz
from gmpy2 import jacobi

from check_equation_pair_rules import ARMS, candidates, make_instance, square_class_key


def reference(record):
    n, budget = record['n'], record['budget']
    classes = {}
    for i,(x,y,_,_) in enumerate(candidates(n,record['arm']),1):
        if i > budget:
            break
        if gcd(x,n) != 1:
            continue
        factorization = fmpz(abs(y)).factor()
        d = (-1 if y < 0 else 1)*prod(int(p) for p,e in factorization if int(e)%2)
        if abs(d) == 1:
            continue
        t = isqrt(y//d)
        assert d*t*t == y
        modular_root = x*pow(t,-1,n)%n
        canonical_root = min(modular_root,(-modular_root)%n)
        if classes.setdefault(d,canonical_root) != canonical_root:
            return i
    return None


def count_tag_opportunities(record):
    # Give both policies the same hash buckets and retain every distinct candidate.
    n = record['n']
    seen = set()
    buckets = defaultdict(list)
    outcomes = Counter()
    stop = record['first_pair']['at'] if record['first_pair'] else record['budget']
    for i,(x,y,v,k) in enumerate(candidates(n,'cf'),1):
        if i > stop:
            break
        assert k == 1
        if gcd(x,n) != 1:
            continue
        key = min(x%n,(-x)%n),y
        if key in seen:
            continue
        seen.add(key)
        if isqrt(abs(y))**2 == abs(y):
            continue
        sign = int(jacobi(x,n)) * (-1 if n%8 == 5 and x%2 and v else 1)
        bucket = buckets[square_class_key(y)]
        for a,b,label in bucket:
            outcomes['all_local_matches'] += 1
            if label == sign:
                outcomes['same_sign'] += 1
            square = b*y
            z = isqrt(square)
            if z*z == square:
                d = gcd(x*a-z,n)
                splits = 1 < d < n
                assert splits == (label != sign)
                if splits:
                    assert record['first_pair'] and i == stop
                    return outcomes
        bucket.append((x,y,sign))
    assert record['first_pair'] is None
    return outcomes


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('results', type=Path)
    args = parser.parse_args()
    rows = [json.loads(line) for line in args.results.read_text().splitlines()]
    assert len(rows) == 120 and len({(r['bits'],r['index'],r['arm']) for r in rows}) == 120
    reference_checks = 0
    opportunity = Counter()
    for r in rows:
        n = r['n']
        assert make_instance(r['bits'],r['index']) == n
        if r['first_pair']:
            h = r['first_pair']
            x, a = h['earlier'][1:3]
            v, b = h['later'][1:3]
            z = isqrt(a*b)
            assert z*z == a*b and isqrt(abs(a))**2 != abs(a) and isqrt(abs(b))**2 != abs(b)
            assert 1 < h['factor'] < n and gcd(x*v-z,n) == h['factor'] and n % h['factor'] == 0
        for key in ('first_matrix','first_square','first_incidental'):
            if r[key]:
                d = r[key][1]
                assert 1 < d < n and n%d == 0
        if r['index'] < 2:
            assert reference(r) == (r['first_pair']['at'] if r['first_pair'] else None)
            reference_checks += 1
        if r['arm'] == 'cf':
            opportunity.update(count_tag_opportunities(r))
    print(json.dumps(dict(records=len(rows), independent_reference_checks=reference_checks,
                          cf_exact_comparison_counts=dict(opportunity))))
    for bits in (40,52):
        for arm in ARMS:
            group = [r for r in rows if r['arm'] == arm and r['bits'] == bits]
            stats = {}
            for key in ('first_pair','first_matrix','first_square','first_incidental'):
                times = [v['at'] if key == 'first_pair' else v[0] for r in group if (v:=r[key])]
                ordered = times + [float('inf')]*(len(group)-len(times))
                m = median(ordered)
                stats[key] = dict(success=len(times), median_generated=m if m != float('inf') else None)
            print(json.dumps(dict(bits=bits,arm=arm,**stats)))
