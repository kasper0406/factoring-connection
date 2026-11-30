"""Certify parity dependencies that require both halves of the held-back CADO rows."""

import argparse
from functools import reduce
import json
from math import gcd
from operator import xor
from pathlib import Path

from check_cubic_quadratic_rows import old_signatures
from check_free_relation_supply import N, fixture_rows
from repair_square_certificates import certificate, words


def insert(basis, word, mask):
    while word:
        pivot = word.bit_length()
        if pivot not in basis:
            basis[pivot] = (word, mask)
            return None
        value, lift = basis[pivot]
        word ^= value
        mask ^= lift
    return mask


def compare(fixture, gp):
    ordinary, free = fixture_rows(fixture)
    ol, fl = old_signatures(fixture)
    rows = [('free', p, 0) for p,_,_ in free] + [('linear',a,b) for a,b,_ in ordinary]
    labels = list(words(rows, fl + ol))
    first = len(free) + 2050
    old = {}
    for i in range(first):
        insert(old, labels[i], 1 << i)
    pivots = sorted(old, reverse=True)
    halves = [{}, {}]
    sizes = [0, 0]
    for j, word in enumerate(labels[first:]):
        lift = 1 << (first+j)
        for bit in pivots:
            if word & (1 << (bit-1)):
                value, mask = old[bit]
                word ^= value
                lift ^= mask
        index = j % 2
        insert(halves[index], word, lift)
        sizes[index] += 1
    combined = dict(halves[0])
    different = []
    for word, lift in halves[1].values():
        dep = insert(combined, word, lift)
        if dep is not None:
            different.append(dep)

    dimension = len(halves[0]) + len(halves[1]) - len(combined)
    assert dimension == len(different)
    kw = dict(square=0, split=0)
    witnesses = []
    ratios = []
    for dep in different:
        idx = [i for i in range(len(rows)) if dep >> i & 1]
        assert reduce(xor, (labels[i] for i in idx), 0) == 0
        groups = [(i-first) % 2 for i in idx if i >= first]
        assert set(groups) == {0,1}
        cert = certificate(rows, dep, first, gp)
        if cert['exact_square']:
            kw['square'] += 1
            ratios.append(cert['x'] * pow(cert['y'], -1, N) % N)
            if 1 < cert['gcd_minus'] < N:
                assert N % cert['gcd_minus'] == 0
                kw['split'] += 1
                if len(witnesses) < 2:
                    witnesses.append(dict(rows=[rows[i] for i in idx], left=groups.count(0),
                                          right=groups.count(1), certificate=cert))
    # Products of these already-verified congruences need only modular checks.
    signed_roots = [1]
    for z in ratios:
        assert z*z % N == 1
        signed_roots += [t*z % N for t in signed_roots]
    product_splits = sum(1 < gcd(z-1, N) < N for z in signed_roots)
    assert product_splits == (len(signed_roots)//2 if kw['split'] else 0)
    return dict(base_rows=first, base_rank=len(old), group_sizes=sizes,
                residual_ranks=[len(h) for h in halves], union_residual_rank=len(combined),
                intersection_rank=dimension, new_individual_nullities=[n-len(h) for n,h in zip(sizes,halves)],
                mixed_exact=kw['square'], mixed_split=kw['split'], basis_root_ratios=ratios,
                combinations=len(signed_roots), combinations_split=product_splits, examples=witnesses)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixture', type=Path)
    parser.add_argument('--gp', default='gp')
    args=parser.parse_args()
    print(json.dumps(compare(args.fixture, args.gp)))
