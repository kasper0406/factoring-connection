"""Validate the native surplus benchmark and print its paired descriptive statistics."""

import argparse
from collections import defaultdict
from fractions import Fraction
import json
from math import ceil, isclose
from statistics import geometric_mean, mean, median


def summarize(records):
    groups = defaultdict(dict)
    levels = ('1/1', '5/4', '3/2', '2/1')
    for row in records:
        bits, index, n = row['bits'], row['index'], row['n']
        assert n.bit_length() == bits
        for level in row['multipliers']:
            assert row['batches'] == ceil(Fraction(level)*row['first_batches'])
            assert level not in groups[bits, index]
            groups[bits, index][level] = row
        if row['factor'] is not None:
            d = row['factor']
            assert 1 < d < n and n % d == 0
        total = sum(row[k] for k in ('setup_s', 'sieve_s', 'failed_probes_s', 'filter_s',
                                      'block_wiedemann_s', 'characters_sqrt_s'))
        assert isclose(total, row['total_s'])
    assert set(groups) == {(bits, i) for bits in (110, 118) for i in range(6)}
    for rows in groups.values():
        assert set(rows) == set(levels)
        assert len({r['n'] for r in rows.values()}) == 1
        assert [rows[l]['raw'] for l in levels] == sorted(r['raw'] for r in rows.values())
    print(f'{len(groups)} inputs, {len(records)} prefix solves, '
          f'{sum(r["factor"] is not None for r in records)} verified splits')
    for level in levels:
        pairs = [(rows['1/1'], rows[level]) for rows in groups.values()
                 if rows['1/1']['factor'] and rows[level]['factor']]
        if not pairs:
            continue
        speeds = [a['total_s']/b['total_s'] for a,b in pairs]
        result = dict(level=level, paired_inputs=len(pairs), faster=sum(r > 1 for r in speeds),
                      wins_weight=sum(b['sparse_nonzeros'] < a['sparse_nonzeros'] for a,b in pairs),
                      wins_solve=sum(b['block_wiedemann_s'] < a['block_wiedemann_s'] for a,b in pairs),
                      median_paired_speed=median(speeds), geometric_paired_speed=geometric_mean(speeds),
                      median_paired_total_s_ratio=median(1/r for r in speeds))
        for key in ('raw', 'matrix_rows', 'sparse_nonzeros', 'sieve_s', 'filter_s',
                    'block_wiedemann_s', 'characters_sqrt_s', 'total_s'):
            result['median_ratio_'+key] = median(b[key]/a[key] for a,b in pairs)
            result['mean_'+key] = mean(b[key] for _,b in pairs)
        print(json.dumps(result))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('measurements', type=argparse.FileType('r'))
    args = parser.parse_args()
    summarize([json.loads(line) for line in args.measurements])
