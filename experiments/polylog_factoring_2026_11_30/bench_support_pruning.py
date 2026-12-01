"""Trace certified supports by q interval and test prospective skip rules."""

import argparse
import json
import os
from pathlib import Path
import random
import tempfile
from time import perf_counter

from bench_native_surplus import trial
from bench_sieve_stopping import instance


BANDS = 24
TRAIN = 'native-surplus-holdout'
TEST = 'prospective-q-skip-v1'


def trace_support(result, directory, chunks, raw, collection):
    if 'full' not in result['multipliers']:
        return
    start = perf_counter()
    if result['factor'] is None:
        raise ValueError('Full-range solve has no certificate to trace.')
    chosen = directory / f"sq.{result['sqrt_attempts'] - 1:03d}"
    pairs = {tuple(map(int, line.split())) for line in chosen.read_text().splitlines()}
    owners = {p: [] for p in pairs if p[1]}
    for i, chunk in enumerate(chunks):
        found = set()
        for line in chunk.read_text().splitlines():
            if line and not line.startswith('#'):
                pair = tuple(map(int, line.split(':', 1)[0].split(',')))
                if pair in owners:
                    found.add(pair)
        for pair in found:
            owners[pair].append(i)
    support = [0.0] * len(chunks)
    for origins in owners.values():
        assert origins, 'missing sieve coordinate in a native square root'
        for i in origins:
            support[i] += 1 / len(origins)
    assert abs(sum(support) - len(owners)) < 1e-6
    result.update(support=support, sieve_cumulative=collection, raw_cumulative=raw,
                  selected_free=len(pairs)-len(owners), selected_sieved=len(owners),
                  trace_s=perf_counter()-start)


def train(cado):
    for bits in (110, 118):
        for i in range(6):
            n = instance(bits, i, TRAIN)
            with tempfile.TemporaryDirectory() as tmp:
                for r in trial(cado, Path(tmp), n, i, multiples=((1,1), (2,1), (4,1), (8,1)),
                               exhaust=True, observe=trace_support):
                    print(json.dumps(dict(bits=bits, index=i, **r)), flush=True)


def skip_lists(training):
    support = [0.0]*BANDS
    counts = [0]*BANDS
    seconds = [0.0]*BANDS
    inputs = set()
    for row in training:
        if 'full' not in row['multipliers']:
            continue
        inputs.add((row['bits'], row['index']))
        for i in range(BANDS):
            support[i] += row['support'][i]
            counts[i] += row['raw_cumulative'][i] - (row['raw_cumulative'][i-1] if i else 0)
            seconds[i] += row['sieve_cumulative'][i] - (row['sieve_cumulative'][i-1] if i else 0)
    assert inputs == {(b, i) for b in (110, 118) for i in range(6)}
    rules = {}
    for name, scores in [('support', support), ('yield', counts)]:
        rules[name] = [1 + min(range(j,j+4), key=lambda i: (scores[i]/seconds[i], i))
                       for j in range(0, BANDS, 4)]
    return rules


def evaluate(cado, training_file, replicate=False):
    rules = skip_lists([json.loads(line) for line in training_file.read_text().splitlines()])
    for bits in (110, 118):
        cohort = 'prospective-q-skip-replication' if replicate else TEST
        for i in range(8 if replicate else 4):
            n = instance(bits, i, cohort)
            order_key = 'prune-2' if replicate else 'prune-1'
            rng = random.Random(f'{order_key}/{bits}/{i}')
            skip = dict(rules, ordinary=[], random=[rng.randrange(j+1,j+5) for j in range(0,BANDS,4)])
            arms = list(skip)
            rng.shuffle(arms)
            for arm in arms:
                omit = set(skip[arm])
                order = [j for j in range(1,108) if j not in omit]
                with tempfile.TemporaryDirectory() as tmp:
                    for r in trial(cado, Path(tmp), n, i, multiples=((1,1),), order=order):
                        print(json.dumps(dict(bits=bits, index=i, arm=arm, omitted=sorted(omit),
                                              collected=order[:r['batches']], **r)), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cado_lib', type=Path)
    parser.add_argument('--training-file', type=Path)
    parser.add_argument('--replicate', action='store_true')
    args = parser.parse_args()
    if args.replicate and not args.training_file:
        parser.error('--replicate requires --training-file')
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    if args.training_file is None:
        train(args.cado_lib.resolve())
    else:
        evaluate(args.cado_lib.resolve(), args.training_file, args.replicate)
