"""Verify class predictions with PARI reduced forms and post-search CRT truth."""
import argparse
from ast import literal_eval
from collections import Counter
import json
from math import gcd, isqrt
from pathlib import Path
from statistics import median
from subprocess import run

from sympy import factorint, primerange, sqrt_mod

from check_mckee_quartic import BOTH, SIZES, QuarticTable, cohort, labels


def verify_class_table(d, gp):
    bound = isqrt(4*d//3)
    requests = []
    moduli = []
    for k in range(1, bound+1):
        for h in range(k):
            if (h*h+d) % k:
                continue
            c = (h*h+d)//k
            requests.append(f'print(Vec(qfbred(Qfb({k},{2*h},{c}))))')
            moduli.append(k)
    forms = set()
    for a in range(1, bound+1):
        for h in range(-(a//2), a//2+1):
            c, rem = divmod(h*h+d, a)
            if rem or c < a or (h < 0 and (2*abs(h) == a or c == a)):
                continue
            forms.add((a, 2*h, c))
    for exponent in (2, 4):
        for a, b, c in sorted(forms):
            requests.append(f'print(Vec(qfbpow(Qfb({a},{b},{c}),{exponent})))')
    proc = run([gp, '-fq'], input='\n'.join(requests)+'\n', capture_output=True, text=True, check=True)
    assert not proc.stderr, proc.stderr
    values = [tuple(literal_eval(line)) for line in proc.stdout.splitlines()]
    assert len(values) == len(requests)
    size = len(forms)
    squares = set(values[-2*size:-size])
    fourth = set(values[-size:])
    assert len(squares) == size//2 and len(fourth) == size//4 and fourth < squares <= forms

    by_norm = [set() for _ in range(bound+1)]
    for k, value in zip(moduli, values):
        assert value not in by_norm[k]  # distinct orientations give distinct classes
        by_norm[k].add(value)
    table = QuarticTable(d, bound)
    recovered = set()
    for k in range(1, bound+1):
        possible = by_norm[k] & squares
        assert bool(table.locally_allowed(k)) == bool(possible)
        if possible:
            sign, orientations = table.classify(k)
            positive = len(possible & fourth)
            negative = len(possible - fourth)
            assert orientations == positive+negative
            expected = BOTH if positive and negative else 1 if positive else -1
            assert sign == expected
            if sign == BOTH:
                assert positive == negative
            recovered.update(possible)
    assert recovered == squares
    return bound, size


def verify_inputs(path, holdout):
    rows = [json.loads(s) for s in Path(path).read_text().splitlines()]
    inputs = cohort('mckee-coverage-v1', 12) if holdout else cohort()
    assert [(r['bits'], r['promise'], r['index'], r['n']) for r in rows] == list(inputs)
    for row in rows:
        n = row['n']
        p, q = sorted(factorint(n))
        assert p*q == n and p != q and p%4 == q%4 == row['promise']
        seed = labels(n)
        if seed is None:
            assert row['offset'] is None
            continue
        a, d, off = seed
        assert (a, d, off) == (row['a'], row['d'], row['offset'])
        if 'seed_factor' in row:
            assert row['seed_factor'] == gcd(a, n) > 1
            continue
        target = row['target']
        bound = row['bound']
        assert bound == isqrt(4*d//3) and bound < p
        mixed = (a + p*((-2*a*pow(p, -1, q)) % q)) % n
        points = set()
        for y in range(1, isqrt((bound*n-1)//d)+1):
            for x in {mixed*y % n, -mixed*y % n}:
                if gcd(x,y) != 1 or gcd(x*y,n) != 1:
                    continue
                k, rem = divmod(x*x+d*y*y, n)
                assert rem == 0
                if k <= bound:
                    points.add((k, x, y))
        saved = row['productive']
        assert points == {tuple(pt[:3]) for pt in saved} and len(points) == len(saved)
        assert target == (1 if p%4 == 1 else -1)
        assert all(s in (BOTH,target) and f == gcd(x-a*y,n) in (p,q) for k,x,y,s,f in saved)
        # At these sizes k and all nonzero coordinates cannot have a direct shared
        # prime: p|x or p|y would force p^2|kN since d is a unit.
        assert not row['coordinate_factors'] and points
        if holdout:
            for result in row['ranks'].values():
                assert 1 <= result['first'] <= result['size']
    return rows


def report(rows, holdout):
    valid = [r for r in rows if 'classes' in r]
    print('labels', len(valid), '/', len(rows))
    for bits in SIZES:
        group = [r for r in valid if r['bits'] == bits]
        counts = Counter()
        for r in group:
            sign = str(r['target'])
            for key in ('classes','square_tests'):
                bins = r[key]
                counts[key] += sum(bins.values())
                counts[key+'_kept'] += bins['0']+bins[sign]
            counts['ambiguous'] += r['classes']['0']
            counts['points'] += len(r['productive'])
        print(bits, len(group), dict(counts))
    if holdout:
        for group in [[r for r in valid if r['bits'] == b] for b in SIZES]+[valid]:
            for arm in group[0]['ranks']:
                values = [r['ranks'][arm] for r in group]
                firsts = [v['first'] for v in values]
                print(group[0]['bits'] if group != valid else 'all', arm,
                      [sum(n <= t for n in firsts) for t in (16,64,256)],
                      'median rank', median(firsts), 'median fraction',
                      round(median(v['first']/v['size'] for v in values), 4))


def verify_streams(paths, holdout):
    for path, paired in zip(paths, (True, False)):
        rows = [json.loads(s) for s in Path(path).read_text().splitlines()]
        inputs = cohort('mckee-coverage-v1', 12) if paired else cohort('mckee-stream-v1', 8, (56,64,80))
        assert [(r['bits'],r['promise'],r['index'],r['n']) for r in rows] == list(inputs)
        for i, r in enumerate(rows):
            n = r['n']
            seed = labels(n)
            if seed is None:
                assert r['offset'] is None
                continue
            a, d, off = seed
            assert off == r['offset']
            if 'seed_factor' in r:
                assert r['seed_factor'] == gcd(a, n) > 1
                continue
            assert a == r['a'] and d == r['d']
            for arm in ('blind','promised'):
                stream = r[arm]
                candidates = stream['k']
                assert len(candidates) == len(set(candidates)) <= 64
                if paired:
                    key = 'blind_coverage' if arm == 'blind' else 'promise_coverage'
                    rank = holdout[i]['ranks'][key]
                    assert len(candidates) == min(64,rank['size'])
                    assert (stream['hits'][0][0] if stream['hits'] else None) == (
                        rank['first'] if rank['first']<=64 else None)
                else:
                    assert len(candidates) == 64
                hits = []
                tests = 0
                for j,k in enumerate(candidates,1):
                    assert 1 <= k <= r['bound']
                    for residue in sqrt_mod(k*n,d,all_roots=True):
                        for x in range(residue or d, isqrt(k*n-d)+1, d):
                            tests += 1
                            y = isqrt((k*n-x*x)//d)
                            if x*x+d*y*y != k*n or gcd(x,y) != 1 or gcd(x*y,n) != 1:
                                continue
                            f = gcd(x-a*y,n)
                            if 1 < f < n:
                                hits.append([j,k,x,y,f])
                assert sorted(hits) == sorted(stream['hits']) and tests == stream['square_tests']
        print('Verified both saved prefixes and square tests on', len(rows), 'inputs including label failures.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('census')
    parser.add_argument('holdout')
    parser.add_argument('--gp', default='gp')
    parser.add_argument('--streams', nargs=2, metavar=('HOLDOUT','LARGER'))
    args = parser.parse_args()
    fields = [p for p in primerange(17,4097) if p%8 == 1]
    counts = [verify_class_table(d,args.gp) for d in fields]
    print('PARI checks:',len(fields),'fields,',sum(v[0] for v in counts),'candidate norms,',
          sum(v[1] for v in counts),'reduced forms')
    for data, holdout in ((args.census,False),(args.holdout,True)):
        checked = verify_inputs(data,holdout)
        report(checked, holdout)
        if holdout and args.streams:
            verify_streams(args.streams, checked)
