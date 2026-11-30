"""Repair missing rational and algebraic columns of the 11 archived quadratic rows."""

import argparse
from collections import Counter, defaultdict
from itertools import product
import json
from math import gcd, isqrt, prod
from pathlib import Path

from gmpy2 import next_prime, primorial

from check_cubic_quadratic_rows import BAD, CUBIC, G0, G1, corrected_labels, factor, old_signatures, rational_labels, roots
from check_free_relation_supply import fixture_rows
from check_nfs_prime_square import smooth_mask
from repair_square_certificates import analyze

BOUND = 131100
PRIMORIAL = primorial(BOUND)
SMALL_CLASSES = (1, 2, 3, 5, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53)


def square_class_points(requests, archive):
    """Enumerate primitive G1*a+G0*b = +/-s*k^2 in a fixed box by CRT."""
    factors = [p for p, _ in factor(G1)]
    assert prod(factors) == G1
    tables, multipliers = [], []
    for p in factors:
        table = defaultdict(list)
        for k in range(p):
            table[k*k % p].append(k)
        tables.append(table)
        multipliers.append((G1//p)*pow(G1//p, -1, p))
    classes = list(SMALL_CLASSES)+sorted({lab[1] for lab in requests if lab[0] == 'r'})
    points = {}
    for s in classes:
        for d in (s, -s):
            residues = [(G0*pow(d, -1, p)) % p for p in factors]
            for b in range(1, 4097):
                options = [table.get(c*b % p, ()) for table,c,p in zip(tables, residues, factors)]
                if not all(options):
                    continue
                sign = 1 if d > 0 else -1
                lo, hi = sorted((sign*(G0*b-G1*524288), sign*(G0*b+G1*524288)))
                if hi < 1:
                    continue
                kmin = isqrt((max(1, lo)-1)//s)+1
                kmax = isqrt(hi//s)
                for component in product(*options):
                    root = sum(x*y for x,y in zip(component, multipliers)) % G1
                    for k in range(kmin+(root-kmin) % G1, kmax+1, G1):
                        a = (d*k*k-G0*b)//G1
                        if gcd(a,b) == 1 and (a,b) not in archive:
                            assert G1*a+G0*b == d*k*k and abs(a) <= 524288 and (a,b) not in points
                            points[a,b] = s
    return points, len(classes)*2*4096


def lattice_points(label):
    p = label[1]
    r = -G0*pow(G1, -1, p) % p if label[0] == 'r' else label[2]
    bmax = isqrt(131072*p//320)
    amax = 160*bmax
    points = []
    visits = 0
    for b in range(1, bmax+1):
        line = range(-amax+(r*b+amax) % p, amax+1, p)
        visits += len(line)
        points.extend((a,b) for a in line if gcd(a,b) == 1)
    return points, visits


def alternative_labels(requests):
    # Same side and, for algebraic labels, identical splitting type.
    used = {lab[1] for lab in requests}
    alternatives = []
    for label in sorted(requests):
        p = label[1]
        while True:
            p = int(next_prime(p))
            if p in used or BAD % p == 0 or G1 % p == 0:
                continue
            if label[0] == 'r' or len(roots(p)) == len(roots(label[1])):
                break
        alternatives.append(('r',p) if label[0] == 'r' else ('a',p,roots(p)[0]))
        used.add(p)
    return alternatives


def make_points(labels, squares, archive):
    used = set(squares) | archive
    points = []
    visits = 0
    for label in labels:
        batch, n = lattice_points(label)
        visits += n
        points.extend(pt for pt in batch if pt not in used)
        used.update(batch)
    return points, visits


def neighbors(points, excluded):
    result = []
    used = set()
    for a,b in points:
        offset = 1
        while True:
            pt = (a+offset,b)
            if pt not in excluded and pt not in used and gcd(*pt) == 1:
                used.add(pt)
                result.append(pt)
                break
            offset = -offset if offset > 0 else 1-offset
    return result


def collect(points, squares=None):
    counts = Counter()
    pool = {}
    for i in range(0, len(points), 4096):
        block = points[i:i+4096]
        if squares is None:
            counts['rational_smoothness_tests'] += len(block)
            mask = smooth_mask([G1*a+G0*b for a,b in block], PRIMORIAL)
            block = [pt for pt,ok in zip(block,mask) if ok]
        counts['algebraic_smoothness_tests'] += len(block)
        norms = [((CUBIC[3]*a+CUBIC[2]*b)*a+CUBIC[1]*b*b)*a+CUBIC[0]*b**3 for a,b in block]
        mask = smooth_mask(norms, PRIMORIAL)
        for (a,b),z,ok in zip(block,norms,mask):
            if not ok:
                continue
            if squares is None:
                sig = rational_labels(G1*a+G0*b)
            else:
                s = squares[a,b]
                sig = {('r',s)} if s != 1 else set()
            sig.update(('a',p,a*pow(b,-1,p) % p) for p,e in factor(z) if e % 2 and BAD % p)
            pool['linear',a,b] = sig
    counts['coordinates'] = len(points)
    counts['retained_after_norm_tests'] = len(pool)
    return pool, counts


def summarize(study, arm, counts, pool, permitted, base_rows, base_sigs, quads, quad_sigs, gp):
    permitted_pool = {row:sig for row,sig in pool.items() if sig <= permitted}
    fitted = analyze(permitted_pool, base_rows, base_sigs, quads, quad_sigs, gp, check='all')
    full = analyze(pool, base_rows, base_sigs, quads, quad_sigs, gp, check='quadratics')
    print(json.dumps(dict(study=study, arm=arm, work=counts, support_filtered=fitted,
                          all_norm_survivors=full)), flush=True)


def experiment(study, selected, archive, base_rows, base_sigs, quadratics, signatures, gp):
    quads = [quadratics[i] for i in selected]
    qs = [signatures[i] for i in selected]
    seen = set().union(*base_sigs)
    requests = set().union(*qs)-seen
    squares, scans = square_class_points(requests, archive)
    square_pool, square_work = collect(list(squares), squares)
    common = (base_rows,base_sigs,quads,qs,gp)
    target, visits = make_points(sorted(requests), squares, archive)
    lattice_pool, lattice_work = collect(target)
    print(json.dumps(dict(study=study, selected=selected, missing_labels=sorted(requests),
                          squareclass_rows_scanned=scans, squareclass_work=square_work,
                          requested_lattice_visits=visits, requested_lattice_work=lattice_work)), flush=True)
    if study == 'pilot':
        for arm,pool,cost in [('square_class_only',square_pool,square_work),('requested_lattices_only',lattice_pool,lattice_work)]:
            summarize(study, arm, cost, pool, seen|requests, *common)
    summarize(study, 'targeted', lattice_work+square_work, square_pool|lattice_pool, seen|requests, *common)

    # Fresh ordinary points from the same rows b, with nearby a and no overlap.
    nearby = neighbors(list(squares)+target, archive.union(squares,target))
    other_pool, other_work = collect(nearby)
    summarize(study, 'neighbor', other_work, other_pool, seen|requests, *common)
    del nearby, target, other_pool

    # This control also gets a prime divisor for free on each lattice. Both arms
    # share the square-class points. Give the control its own extra columns too.
    other_labels = alternative_labels(requests)
    alternate, other_visits = make_points(other_labels, squares, archive)
    other_pool, other_work = collect(alternate)
    print(json.dumps(dict(study=study, alternate_labels=other_labels, alternate_visits=other_visits,
                          alternate_lattice_work=other_work)), flush=True)
    summarize(study, 'alternate_primes', other_work+square_work, square_pool|other_pool,
              seen|requests|set(other_labels), *common)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('fixture', type=Path)
    ap.add_argument('--gp', default='gp')
    ap.add_argument('--study', choices=['pilot','pooled','both'], default='both')
    args = ap.parse_args()
    ordinary, free = fixture_rows(args.fixture)
    ordinary_sigs, free_sigs = old_signatures(args.fixture)
    base_sigs = ordinary_sigs[:2050]+free_sigs
    base_rows = [('linear',a,b) for a,b,_ in ordinary[:2050]]+[('free',p,0) for p,_,_ in free]
    archive = {(a,b) for a,b,_ in ordinary}
    raw = Path(__file__).resolve().parents[1]/'raw/smoothenum/cubic_quadratic_rows.jsonl'
    record = next(r for line in raw.read_text().splitlines() if (r:=json.loads(line)).get('witnesses'))
    quadratics = [('quadratic',w['u'],w['v']) for w in record['witnesses']]
    signatures = [corrected_labels(u,v)[0] for _,u,v in quadratics]
    seen = set().union(*base_sigs)
    missing = [sig-seen for sig in signatures]
    pilot = min(range(len(missing)), key=lambda i:(len(missing[i]),sum(k[0]=='a' for k in missing[i]),i))
    for study, selected in [('pilot',[pilot]),('pooled',list(range(len(missing))))]:
        if args.study in ('both',study):
            experiment(study, selected, archive, base_rows, base_sigs, quadratics, signatures, args.gp)
