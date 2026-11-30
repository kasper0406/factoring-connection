"""Validate prefix accounting and summarize paired collection and pruning outcomes."""

import argparse
from collections import defaultdict
import json
from math import isclose
from statistics import geometric_mean, mean, median


def groups(path, dimensions):
    data = defaultdict(dict)
    for line in path:
        row = json.loads(line)
        assert row['n'].bit_length() == row['bits']
        if row['factor'] is not None:
            assert 1 < row['factor'] < row['n'] and row['n'] % row['factor'] == 0
        assert isclose(row['total_s'], sum(row[k] for k in
            ('setup_s','sieve_s','failed_probes_s','filter_s','block_wiedemann_s','characters_sqrt_s')))
        for label in dimensions(row):
            case = data[row['bits'], row['index']]
            assert label not in case
            case[label] = row
    for case in data.values():
        assert len({r['n'] for r in case.values()}) == 1
    return data


def sweep_summary(data):
    assert set(data) == {(b,i) for b in (110,118) for i in range(6)}
    break_even, coverage, support, raw_fraction = [], [], [], []
    for case in data.values():
        full, base = case['full'], case['1/1']
        assert full['batches'] == len(full['support']) == len(full['sieve_cumulative']) == 107
        assert full['raw'] == full['raw_cumulative'][-1]
        assert isclose(sum(full['support']), full['selected_sieved'])
        assert full['sieve_cumulative'] == sorted(full['sieve_cumulative'])
        assert full['raw_cumulative'] == sorted(full['raw_cumulative'])
        downstream = base['filter_s'] + base['block_wiedemann_s'] + base['characters_sqrt_s']
        hit = next((k for k,t in enumerate(full['sieve_cumulative'],1)
                    if t-base['sieve_s'] >= downstream), None)
        if hit is not None:
            break_even.append(hit/base['batches'])
        coverage.append(sum(v > 0 for v in full['support']))
        support.append(full['selected_sieved'])
        raw_fraction.append(full['selected_sieved']/full['raw'])
    print(json.dumps(dict(study='training', cases=len(data), cost_s=sum(
        c['full']['total_s']+c['full']['trace_s'] for c in data.values()),
        break_even_cases=len(break_even), break_even_range=[min(break_even), max(break_even)],
        median_break_even=median(break_even), supplying_intervals_range=[min(coverage), max(coverage)],
        median_supplying_intervals=median(coverage), median_selected_sieved=median(support),
        median_selected_to_raw=median(raw_fraction))))
    for label in ('2/1','4/1','8/1','full'):
        pairs = [(v['1/1'],v[label]) for v in data.values() if label in v]
        successful = [(a,b) for a,b in pairs if a['factor'] and b['factor']]
        print(json.dumps(dict(label=label, cases=len(pairs), splits=len(successful), wins=sum(
            b['total_s'] < a['total_s'] for a,b in successful),
            full_range_batches_ratio=[min(b['batches']/a['batches'] for a,b in pairs),
                                      max(b['batches']/a['batches'] for a,b in pairs)],
            cols=[min(b['matrix_cols'] for _,b in pairs),max(b['matrix_cols'] for _,b in pairs)],
            medians={k:median(b[k]/a[k] for a,b in successful) for k in
                     ('raw','matrix_cols','sparse_nonzeros','total_s','sieve_s')})))


def live_summary(data, per_size):
    assert set(data) == {(b,i) for b in (110,118) for i in range(per_size)}
    for case in data.values():
        assert set(case) == {'ordinary','support','yield','random'}
        for row in case.values():
            assert not set(row['collected']).intersection(row['omitted'])
            assert len(row['collected']) == row['first_batches'] == row['batches']
    for label in ('ordinary','support','yield','random'):
        rows = [v[label] for v in data.values()]
        pairs = [(v['ordinary'],v[label]) for v in data.values() if v[label]['factor'] and v['ordinary']['factor']]
        speeds = [a['total_s']/b['total_s'] for a,b in pairs]
        print(json.dumps(dict(arm=label, verified=sum(bool(r['factor']) for r in rows),
            wins=sum(x>1 for x in speeds), median_paired_speed=median(speeds),
            geomean_paired_speed=geometric_mean(speeds), median_time_ratio=median(1/x for x in speeds),
            mean_total_s=mean(r['total_s'] for r in rows), mean_batches=mean(r['batches'] for r in rows),
            mean_delta_s=mean(b['total_s']-a['total_s'] for a,b in pairs),
            omitted=rows[0]['omitted'] if label != 'random' else 'per input')))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('training', type=argparse.FileType('r'))
    parser.add_argument('test', type=argparse.FileType('r'), nargs='?')
    parser.add_argument('--replication', type=argparse.FileType('r'))
    args = parser.parse_args()
    train = groups(args.training, lambda r:r['multipliers'])
    sweep_summary(train)
    if args.test:
        test = groups(args.test, lambda r:[r['arm']])
        assert {r['n'] for v in train.values() for r in v.values()}.isdisjoint(
            {r['n'] for v in test.values() for r in v.values()})
        live_summary(test, 4)
        if args.replication:
            replication = groups(args.replication, lambda r:[r['arm']])
            earlier_n = {r['n'] for d in (train, test) for v in d.values() for r in v.values()}
            assert earlier_n.isdisjoint(r['n'] for v in replication.values() for r in v.values())
            for arm in ('support','yield'):
                assert len({tuple(v[arm]['omitted']) for d in (test, replication)
                            for v in d.values()}) == 1
            live_summary(replication, 8)
