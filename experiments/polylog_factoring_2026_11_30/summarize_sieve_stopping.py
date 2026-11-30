"""Validate the holdout factors and summarize paired runtimes by input."""

import argparse
from collections import Counter, defaultdict
import json
from math import exp, gcd, log
import random
from statistics import mean, median


def summarize(records):
    trials = defaultdict(dict)
    instances = set()
    for r in records:
        key = (r['bits'], r['index'], r['arm'])
        assert r['repeat'] not in trials[key]
        trials[key][r['repeat']] = r
        instances.add(key[:2])
        if r['split']:
            n, d = r['n'], r['factor']
            assert 1 < d < n and n % d == 0 and n.bit_length() == r['bits']
            if r['source'] == 'square':
                x, y = r['x'], r['y']
                assert (x*x - y*y) % n == 0
                assert d in (gcd(x-y, n), gcd(x+y, n), gcd(x, n))
    arms = ('ordinary', 'target', 'surplus', 'shortest')
    assert instances == {(bits, i) for bits in (84, 96) for i in range(12)}
    assert len(records) == 192
    for bits, i in instances:
        by_arm = [trials[bits, i, arm] for arm in arms]
        assert all(set(pair) == {0, 1} for pair in by_arm)
        assert len({r['n'] for pair in by_arm for r in pair.values()}) == 1
    assert len({r['n'] for r in records}) == len(instances)
    for arm in arms:
        wins = 0
        ratios = defaultdict(list)
        for bits, i in sorted(instances):
            base = list(trials[bits, i, 'ordinary'].values())
            test = list(trials[bits, i, arm].values())
            if all(r['split'] for r in base + test):
                ratio = mean(r['seconds'] for r in base) / mean(r['seconds'] for r in test)
                ratios[bits].append(ratio)
                wins += int(ratio > 1)

        rng = random.Random(107)
        strata = [[log(r) for r in group] for group in ratios.values()]
        boots = sorted(exp(mean(v for group in strata for v in rng.choices(group, k=len(group))))
                       for _ in range(20000)) if strata else []
        paired = [r for group in ratios.values() for r in group]
        arm_runs = [r for r in records if r['arm'] == arm]
        splits = [r for r in arm_runs if r['split']]
        print(json.dumps(dict(arm=arm, runs=len(arm_runs), splits=len(splits),
            paired_inputs=len(paired), wins=wins, median_ratio=median(paired) if paired else None,
            geomean_ratio=exp(mean(map(log, paired))) if paired else None,
            bootstrap95=[boots[499], boots[19499]] if boots else None,
            median_ratio_by_bits={b: median(v) for b,v in ratios.items()},
            mean={key:mean(r.get(key, 0) for r in splits) for key in
                  ('seconds', 'batches', 'lattices', 'rows', 'dependencies', 'sqrt_tries',
                   'sqrt_rows', 'setup_seconds', 'scheduling_seconds', 'sieve_seconds',
                   'sqrt_seconds')} if splits else {},
            failures_by_bits=dict(Counter(r['bits'] for r in arm_runs if not r['split'])))))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('measurements', type=argparse.FileType('r'))
    args = parser.parse_args()
    summarize([json.loads(line) for line in args.measurements])
