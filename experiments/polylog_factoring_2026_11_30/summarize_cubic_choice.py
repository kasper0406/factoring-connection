"""Verify native timing coverage, factor certificates and matched root indices."""

import argparse
import json
from math import isclose
from pathlib import Path
from random import Random
from statistics import geometric_mean, mean, median


BITS = (96, 104)
STAGES = ('setup_s', 'sieve_s', 'failed_probes_s', 'filter_s',
          'block_wiedemann_s', 'characters_sqrt_s')


def compare_times(data, before, after):
    strata = [[data[b, i, before]['total_s'] / data[b, i, after]['total_s']
               for i in range(6)] for b in BITS]
    ratios = strata[0] + strata[1]
    rng = Random(109)
    bootstrap = sorted(
        geometric_mean(x for group in strata for x in rng.choices(group, k=len(group)))
        for _ in range(10000)
    )
    print(before, 'over', after, dict(
        wins=sum(x > 1 for x in ratios), median=median(ratios),
        geomean=geometric_mean(ratios), bootstrap95=[bootstrap[249], bootstrap[9749]]
    ))


def validate(path, arms, extra_comparison=None):
    records = [json.loads(line) for line in path.read_text().splitlines()]
    assert len(records) == 48
    data = {(r['bits'], r['index'], r['arm']): r for r in records}
    assert set(data) == {(b, i, a) for b in BITS for i in range(6) for a in arms}
    ordinary, tagged = arms[-2:]
    for bits in BITS:
        for i in range(6):
            cases = [data[bits, i, a] for a in arms]
            assert len({r['n'] for r in cases}) == 1
            for r in cases:
                assert r['n'].bit_length() == bits and 1 < r['factor'] < r['n']
                assert r['n'] % r['factor'] == 0
                assert isclose(r['total_s'], sum(r[k] for k in STAGES))
            before, after = cases[-2:]
            for key in ('raw', 'batches', 'matrix_rows', 'matrix_cols',
                        'sparse_nonzeros', 'dependencies'):
                assert before[key] == after[key]
            assert before['sqrt_attempts'] == after['inspected']
            assert after['skipped'] + after['sqrt_attempts'] == after['inspected']
    for arm in arms:
        rows = [r for r in records if r['arm'] == arm]
        print(arm, dict(mean_s=mean(r['total_s'] for r in rows),
                        mean_batches=mean(r['batches'] for r in rows),
                        total_attempts=sum(r['sqrt_attempts'] for r in rows),
                        mean_sign_s=mean(r['sign_seconds'] for r in rows)))
    for comparator in (ordinary, 'old'):
        compare_times(data, comparator, tagged)
    if extra_comparison:
        compare_times(data, extra_comparison, tagged)
    numbers = {r['n'] for r in records}
    assert len(numbers) == 12
    return numbers


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('monic_file', type=Path)
    parser.add_argument('square_file', type=Path)
    parser.add_argument('even_file', nargs='?', type=Path)
    args = parser.parse_args()
    first = validate(args.monic_file, ('old', 'monic', 'rotated', 'tagged'))
    second = validate(args.square_file, ('old', 'square', 'srotate', 'stag'))
    assert first.isdisjoint(second)
    if args.even_file:
        third = validate(args.even_file, ('old', 'stag', 'even', 'even-tag'),
                         extra_comparison='stag')
        assert third.isdisjoint(first | second)
