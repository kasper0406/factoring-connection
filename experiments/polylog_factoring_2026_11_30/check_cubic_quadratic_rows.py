"""Try monic quadratic sieve elements at partially split primes of the pinned CADO cubic."""

import argparse
from collections import Counter
from functools import lru_cache
import json
from pathlib import Path

from flint import fmpz, fmpz_mod_poly_ctx, fmpz_poly
from gmpy2 import next_prime, primorial
from check_free_relation_supply import CUBIC, G0, G1, LC, fixture_rows
from check_sieve_ideal_repair import rank
from check_nfs_prime_square import smooth_mask

C0, C1, C2, _ = CUBIC
BAD = abs(LC*int(fmpz_poly(list(CUBIC)).discriminant()))


@lru_cache(None)
def roots(p):
    return tuple(sorted(int(r) for r, _ in fmpz_mod_poly_ctx(p)(list(CUBIC)).roots()))


def coordinates():
    """Match the quadratic coefficients modulo p, changing just its constant term."""
    targeted, control = {}, {}
    p = 100
    count = 0
    while count < 24:
        p = int(next_prime(p))
        if BAD % p == 0 or len(roots(p)) != 1:
            continue
        r, = roots(p)
        # f = LC (x-r)(x^2+ux+v) modulo p.
        u = (C2*pow(LC, -1, p)+r) % p
        v = (C1*pow(LC, -1, p)+r*u) % p
        assert (C0+LC*r*v) % p == 0 and pow((u*u-4*v) % p, (p-1)//2, p) == p-1
        w = v+1
        while pow((u*u-4*w) % p, (p-1)//2, p) != p-1:
            w += 1
        assert (w-v) % p
        for table, const in [(targeted, v), (control, w)]:
            u0 = (u+p//2) % p-p//2
            v0 = (const+p//2) % p-p//2
            for i in range(-32, 33):
                for j in range(-32, 33):
                    point = (u0+i*p, v0+j*p)
                    table.setdefault(point, set()).add(p)
        count += 1
    return targeted, control


def resultant(u, v):
    # Reduce f modulo x^2+ux+v, then take the quadratic norm of its linear remainder.
    h = LC*(u*u-v)-C2*u+C1
    j = LC*u*v-C2*v+C0
    return v*h*h-u*h*j+j*j


def rational(u, v):
    return G0*G0-u*G0*G1+v*G1*G1


def factor(n):
    return [(int(p), e) for p, e in fmpz(abs(n)).factor()]


def rational_labels(n):
    return {('r', p) for p, e in factor(n) if e % 2}


def corrected_labels(u, v):
    labels = rational_labels(rational(u, v))
    repaired = []
    for p, e in factor(resultant(u, v)):
        if BAD % p == 0:
            continue
        accounted = 0
        for root in roots(p):
            r = root
            mod = p
            for _ in range(e):
                if (r*r+u*r+v) % mod:
                    break
                accounted += 1
                labels.symmetric_difference_update([('a', p, root)])
                fr = ((LC*r+C2)*r+C1)*r+C0
                derivative = (3*LC*r+2*C2)*r+C1
                assert fr % mod == 0
                r -= mod*((fr//mod)*pow(derivative, -1, p) % p)
                mod *= p
        rest = e-accounted
        if rest:
            assert rest > 0 and rest % 2 == 0 and len(roots(p)) == 1
            assert pow((u*u-4*v) % p, (p-1)//2, p) == p-1
            # A degree-two ideal contributes twice its valuation to the norm.
            if rest % 4 == 2:
                repaired.append(p)
                labels.symmetric_difference_update([('r', p), ('a', p, roots(p)[0])])
    return labels, repaired


def old_signatures(path):
    ordinary, free = fixture_rows(path)
    rows = []
    for a, b, _ in ordinary:
        algebraic = sum(c*a**i*b**(3-i) for i, c in enumerate(CUBIC))
        row = rational_labels(G1*a+G0*b)
        row.update(('a', p, a*pow(b, -1, p) % p)
                   for p, e in factor(algebraic) if e % 2 and BAD % p)
        rows.append(row)
    scalars = []
    for p, _, _ in free:
        assert BAD % p == 0 or len(roots(p)) == 3
        scalars.append({('r', p)} | {('a', p, r) for r in roots(p) if BAD % p})
    return rows, scalars


def sample(points, bound):
    primes = primorial(bound)
    coords = list(points)
    sigs, witnesses = [], []
    survivors = 0
    cubic = fmpz_poly(list(CUBIC))
    for i in range(0, len(coords), 4096):
        block = coords[i:i+4096]
        mask = smooth_mask([rational(u, v) for u, v in block], primes)
        eligible = [pt for pt, ok in zip(block, mask) if ok]
        survivors += len(eligible)
        mask = smooth_mask([resultant(u, v) for u, v in eligible], primes)
        for (u, v), ok in zip(eligible, mask):
            if ok:
                assert cubic.resultant(fmpz_poly([v, u, 1])) == resultant(u, v)
                labels, repaired = corrected_labels(u, v)
                sigs.append(labels)
                witnesses.append(dict(u=u, v=v, selected=sorted(points[u, v]), repaired=repaired))
    return sigs, dict(tests=len(points), rational_smooth=survivors,
                      joint_smooth=len(sigs), witnesses=witnesses)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('c30_purged', type=Path)
    rows, free = old_signatures(parser.parse_args().c30_purged)
    targets, controls = coordinates()
    print(json.dumps(dict(shared_points=len(targets.keys() & controls.keys()))))
    for bound in (16384, 131100):
        for arm, points in [('target', targets), ('control', controls)]:
            sigs, counts = sample(points, bound)
            result = []
            for k in (2050, 2100, len(rows)):
                base = rows[:k]+free
                base_rank = rank(base, 0)
                joint_rank = rank(base+sigs, 0)
                baseline_labels = set().union(*base)
                freq = Counter(label for sig in sigs for label in sig if label not in baseline_labels)
                private = sum(any(freq[key] == 1 for key in sig) for sig in sigs)
                # Free rows for different rational primes have disjoint supports. A
                # missing column that occurs in only one such row rules it out exactly.
                known = {p for sig in free for side, p, *tail in sig if side == 'r'}
                seen = set().union(*base, *sigs)
                extra = []
                for label in sorted(seen):
                    if label[0] != 'r':
                        continue
                    p = label[1]
                    if p in known or BAD % p == 0 or len(roots(p)) != 3:
                        continue
                    labels = {('r', p)} | {('a', p, r) for r in roots(p)}
                    if labels <= seen:
                        extra.append(labels)
                saturated_rank = rank(base+extra, 0)
                saturated_gain = len(sigs)+saturated_rank-rank(base+extra+sigs, 0)
                result.append(dict(ordinary=k, projected_base_nullity=len(base)-base_rank,
                                   extra_complete_split_rows=len(extra),
                                   gain_after_all_split_rows=saturated_gain,
                                   added_nullity=len(sigs)+base_rank-joint_rank,
                                   new_rows_with_unique_column=private))
            print(json.dumps(dict(bound=bound, arm=arm, **counts, projections=result)))
