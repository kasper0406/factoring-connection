"""Verify native timing trial coverage, factor certificates and matched root indices."""

import argparse
import json
from math import isclose
from random import Random
from statistics import mean, median, geometric_mean


def validate(path, arms):
    records = [json.loads(line) for line in path.read_text().splitlines()]
    assert len(records) == 48
    data = {(r['bits'],r['index'],r['arm']):r for r in records}
    assert set(data) == {(b,i,a) for b in (96,104) for i in range(6) for a in arms}
    compared, tagged = arms[-2:]
    for bits in (96,104):
        for i in range(6):
            cases = [data[bits,i,a] for a in arms]
            assert len({r['n'] for r in cases}) == 1
            for r in cases:
                assert r['n'].bit_length() == bits and 1 < r['factor'] < r['n']
                assert r['n'] % r['factor'] == 0
                assert isclose(r['total_s'], sum(r[k] for k in ('setup_s','sieve_s','failed_probes_s',
                                 'filter_s','block_wiedemann_s','characters_sqrt_s')))
            before, after = cases[-2:]
            assert before['raw'] == after['raw'] and before['batches'] == after['batches']
            assert before['matrix_rows'] == after['matrix_rows'] and before['dependencies'] == after['dependencies']
            assert before['sqrt_attempts'] == after['inspected']
            assert after['skipped'] + after['sqrt_attempts'] == after['inspected']
    for a in arms:
        rows = [r for r in records if r['arm']==a]
        print(a, dict(mean_s=mean(r['total_s'] for r in rows), mean_batches=mean(r['batches'] for r in rows),
                      total_attempts=sum(r['sqrt_attempts'] for r in rows), mean_sign_s=mean(r['sign_seconds'] for r in rows)))
    for a in (compared,'old'):
        strata = [[data[b,i,a]['total_s']/data[b,i,tagged]['total_s'] for i in range(6)] for b in (96,104)]
        ratios = sum(strata,[])
        rng = Random(109)
        boot = sorted(geometric_mean(x for group in strata for x in rng.choices(group,k=len(group))) for _ in range(10000))
        print(a,'over',tagged,dict(wins=sum(x>1 for x in ratios),median=median(ratios),
              geomean=geometric_mean(ratios),bootstrap95=[boot[249],boot[9749]]))
    return {r['n'] for r in records}


if __name__ == '__main__':
    from pathlib import Path
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('monic_file',type=Path)
    parser.add_argument('square_file',type=Path)
    args = parser.parse_args()
    old = validate(args.monic_file,('old','monic','rotated','tagged'))
    new = validate(args.square_file,('old','square','srotate','stag'))
    assert len(old) == len(new) == 12 and old.isdisjoint(new)
