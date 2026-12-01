"""Diagnostic for seed-ideal cancellation on the archived c61 polynomial pair."""

import argparse
from collections import Counter, defaultdict, deque
from itertools import chain, combinations
import json
from math import gcd, isqrt, prod
from pathlib import Path
import sys

from flint import fmpz, fmpz_mod_poly_ctx, fmpz_poly
from gmpy2 import primorial

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'polylog_factoring_2026_11_29'))
from check_nfs_prime_square import norm, read_pair, root_rotation, rotate, smooth_mask

ROUTED = (0, 2, 4, 6, 7, 8, 9, 10)
STRIPS = ((-106496, -40960), (40960, 106496))
CUTOFFS = (0, 1024, 4096, 16384, 32768)
RATIONAL = primorial(78682)
ALGEBRAIC = primorial(111342)


def seed_rows(fields, g):
    rows = []
    counts = Counter()
    for b in range(1, 65):
        points = [a for a in chain.from_iterable(range(*s) for s in STRIPS) if gcd(a, b) == 1]
        mask = smooth_mask([g[1]*a + g[0]*b for a in points], RATIONAL)
        candidates = [a for a, ok in zip(points, mask) if ok]
        counts['rational_smooth'] += len(candidates)
        inv = pow(b, -1, 11) if b % 11 else 0
        for k, h in fields.items():
            block = candidates if k == -1 else [a for a in candidates if inv and a*inv % 11 == k]
            mask = smooth_mask([norm(h, a, b) for a in block], ALGEBRAIC)
            for a, ok in zip(block, mask):
                if not ok:
                    continue
                counts['primary' if k == -1 else 'auxiliary'] += 1
                if k != -1 or not inv or a*inv % 11 not in ROUTED:
                    counts['routed_hits'] += 1
                if k != -1:
                    rows.append((k, a, b))
    assert counts == dict(rational_smooth=112014, primary=276, auxiliary=189, routed_hits=316)
    return rows, counts


def signature(row, fields, excluded):
    """Odd valuations only, at good degree-one algebraic primes."""
    k, a, b = row
    h = fields[k]
    labels = set()
    for prime, e in fmpz(abs(norm(h, a, b))).factor():
        p = int(prime)
        if e % 2 and excluded[k] % p:
            root = a*pow(b, -1, p) % p
            assert norm(h, root, 1) % p == 0
            labels.add((k, p, root))
    return labels


def anchors(seed, fields):
    pairs = {}
    eligible = 0
    for sig in seed:
        if not sig:
            continue
        target = max(sig, key=lambda label: label[1])
        k, p, r = target
        if p <= 4096:
            continue
        roots = sorted(int(root) for root, _ in fmpz_mod_poly_ctx(p)(list(fields[k])).roots())
        if len(roots) > 1:
            pairs[target] = (k, p, roots[(roots.index(r) + 1) % len(roots)])
            eligible += 1
    return pairs, eligible


def lattice_scan(anchors_to_test, b_range, fields, g):
    points = set()
    visits = 0
    for k, p, root in anchors_to_test:
        for b in b_range:
            for lo, hi in STRIPS:
                line = range(lo + (root*b - lo) % p, hi, p)
                visits += len(line)
                points.update((k, a, b) for a in line if gcd(a, b) == 1)
    coordinates = sorted({(a, b) for _, a, b in points})
    rational = set()
    for i in range(0, len(coordinates), 8192):
        block = coordinates[i:i+8192]
        mask = smooth_mask([g[1]*a + g[0]*b for a, b in block], RATIONAL)
        rational.update(row for row, ok in zip(block, mask) if ok)
    grouped = defaultdict(list)
    for k, a, b in sorted(points):
        if (a, b) in rational:
            grouped[k].append((a, b))
    hits = []
    for k, block in grouped.items():
        mask = smooth_mask([norm(fields[k], a, b) for a, b in block], ALGEBRAIC)
        hits.extend((k, a, b) for (a, b), ok in zip(block, mask) if ok)
    rough = [(k, a, b) for k, a, b in sorted(points) if (a, b) not in rational]
    return hits, rough, dict(progression_visits=visits, primitive_field_points=len(points),
                      rational_tests=len(coordinates), rational_smooth=len(rational),
                      algebraic_tests=sum(map(len, grouped.values())), smooth_rows=len(hits))


def field_to_field(points, fields, excluded):
    """On rational failures, look for two algebraic fields with smooth norms."""
    by_field = defaultdict(list)
    for k, a, b in points:
        by_field[k].append((a, b))
    first_hits = defaultdict(set)
    for k, block in by_field.items():
        mask = smooth_mask([norm(fields[k], a, b) for a, b in block], ALGEBRAIC)
        for point, ok in zip(block, mask):
            if ok:
                first_hits[point].add(k)
    # Each first hit can use any second field. Share tests on the same coordinate.
    other_tests = 0
    all_hits = {pt: set(ks) for pt, ks in first_hits.items()}
    for k, h in fields.items():
        block = [pt for pt, ks in first_hits.items() if k not in ks]
        other_tests += len(block)
        mask = smooth_mask([norm(h, a, b) for a, b in block], ALGEBRAIC)
        for point, ok in zip(block, mask):
            if ok:
                all_hits[point].add(k)
    pairs = []
    for (a, b), ks in all_hits.items():
        for k, j in combinations(sorted(ks), 2):
            if k not in first_hits[a, b] and j not in first_hits[a, b]:
                continue
            # Project primary-field columns away, allowing arbitrary primary help.
            sig = set()
            for field in (k, j):
                if field != -1:
                    sig.update(signature((field, a, b), fields, excluded))
            pairs.append(sig)
    costs = dict(first_norm_tests=len(points), first_smooth=sum(map(len, first_hits.values())),
                 second_norm_tests=other_tests, pairs=len(pairs))
    first_sigs = [signature((k, a, b), fields, excluded)
                  for (a, b), ks in first_hits.items() for k in ks]
    return pairs, costs, first_sigs


def rank(vectors, cutoff):
    columns = {}
    basis = {}
    for sig in vectors:
        word = 0
        for label in sig:
            if label[1] > cutoff:
                word |= 1 << columns.setdefault(label, len(columns))
        while word:
            pivot = word.bit_length()
            if pivot not in basis:
                basis[pivot] = word
                break
            word ^= basis[pivot]
    return len(basis)


def repair_metrics(seed, fresh, targets):
    new_labels = set().union(*fresh)
    shared = targets & new_labels
    result = {}
    for t in CUTOFFS:
        rs, rf = rank(seed, t), rank(fresh, t)
        joined = rank(chain(seed, fresh), t)
        result[t] = dict(seed_rank=rs, fresh_rank=rf, combined_rank=joined,
                         intersection=rs+rf-joined)
    return dict(repeated_target_ideals=len(shared), ranks=result)


def archive_filter(lines, f, g, bad):
    """Test whether the available CADO control already has a dependency core."""
    columns = defaultdict(set)
    rows = {}
    for line in lines:
        if not line.strip() or line.startswith('#'):
            continue
        pair, rat, alg = line.strip().split(':')
        a, b = map(int, pair.split(','))
        if (a, b) in rows:
            continue
        rational = [int(p, 16) for p in rat.split(',') if p]
        algebraic = [int(p, 16) for p in alg.split(',') if p]
        assert prod(rational) == abs(g[1]*a + g[0]*b)
        assert prod(algebraic) == abs(norm(f, a, b))
        sig = {('r', p) for p, e in Counter(rational).items() if e % 2}
        sig.update(('a', p, a*pow(b, -1, p) % p) for p, e in Counter(algebraic).items()
                   if e % 2 and bad % p)
        rows[a, b] = sig
        for label in sig:
            columns[label].add((a, b))
    original = len(rows)
    singles = deque(label for label, support in columns.items() if len(support) == 1)
    while singles:
        support = columns[singles.popleft()]
        if len(support) != 1:
            continue
        point = next(iter(support))
        for label in rows.pop(point):
            columns[label].remove(point)
            if len(columns[label]) == 1:
                singles.append(label)
    return dict(sample='archived_primary_filter', unique_rows=original, core=len(rows),
                core_nullity=len(rows)-rank(rows.values(), 0))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('poly', type=argparse.FileType(), help='c61.poly or - for stdin')
    ap.add_argument('--cado-relations', type=argparse.FileType(), help='archived CADO control')
    args = ap.parse_args()
    n, f, g = read_pair(args.poly)
    assert gcd(g[1]*f[-1], n) == 1
    fields = {-1: f, **{k: rotate(f, g, *root_rotation(f, g, 11, k)) for k in ROUTED}}
    discs = {}
    for k, h in fields.items():
        poly = fmpz_poly(list(h))
        content, fac = poly.factor()
        assert abs(content) == 1 and len(fac) == 1 and fac[0][0].degree() == 4
        assert norm(h, -g[0], g[1]) % n == 0
        discs[k] = int(poly.discriminant())
    for d, e in combinations(discs.values(), 2):
        assert d*e < 0 or isqrt(d*e)**2 != d*e
    excluded = {k: abs(d*fields[k][-1]) for k, d in discs.items()}
    if args.cado_relations:
        print(json.dumps(archive_filter(args.cado_relations, f, g, excluded[-1])), flush=True)
    rows, counts = seed_rows(fields, g)
    seed = [signature(row, fields, excluded) for row in rows]
    frequency = Counter(label for sig in seed for label in sig)
    counts['with_unique_ideal'] = sum(any(frequency[label] == 1 for label in sig) for sig in seed)
    pairs, eligible = anchors(seed, fields)
    targets, controls = set(pairs), set(pairs.values())
    assert len(targets) == len(controls)
    print(json.dumps(dict(sample='seed', counts=counts, eligible_seeds=eligible,
                          distinct_targets=len(targets), targets_in_control=len(targets & controls))),
          flush=True)
    pooled = defaultdict(list)
    for first_b in (65, 129):
        for arm, lines in [('targeted', targets), ('other_root', controls)]:
            hits, rough, costs = lattice_scan(lines, range(first_b, first_b+64), fields, g)
            fresh = [signature(row, fields, excluded) for row in hits]
            pooled[arm].extend(fresh)
            bridges, bridge_costs, first_sigs = field_to_field(rough, fields, excluded)
            pooled[arm+'_free_rational'].extend(fresh + first_sigs)
            pooled[arm+'_with_pairs'].extend(fresh + bridges)
            print(json.dumps(dict(sample=f'b={first_b}..{first_b+63}', arm=arm+'_rough_pairs',
                                  costs=bridge_costs, **repair_metrics(seed, bridges, targets))),
                  flush=True)
            print(json.dumps(dict(sample=f'b={first_b}..{first_b+63}', arm=arm, costs=costs,
                                  **repair_metrics(seed, fresh, targets))), flush=True)
    for arm, fresh in pooled.items():
        print(json.dumps(dict(sample='pooled', arm=arm, **repair_metrics(seed, fresh, targets))))


if __name__ == '__main__':
    main()
