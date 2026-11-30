"""Run or summarize the two-stream experiment in parallel-formula-pools.md."""

import argparse
from collections import Counter
from copy import deepcopy
import json
from pathlib import Path

from replay_stalled_blocks import MENU, WIDTH, advance, block, checkpoint, cohort, ease_score, repair_score
from summarize_stalled_blocks import agent_choice, verify

TAG = 'stalled-shared-formula-v1'
SIZES = (36, 40, 44, 48)
CASES_PER_GROUP = 24
ALTERNATIVES = tuple(k for k in MENU if k != 1)


def one_stream(state, k, offset, width):
    probes, proof = advance(deepcopy(state), k, offset, width)
    verify(state.n, proof)
    return dict(probes=probes, proof=proof)


def shared_streams(state, cursor, k):
    branch = deepcopy(state)
    n = state.n
    ordinary = block(n, 1, cursor, WIDTH)
    alternate = block(n, k, 0, WIDTH)
    for step, (x, z) in enumerate(zip(ordinary, alternate, strict=True)):
        proof = branch.add(x, x*x-n)
        if proof:
            verify(n, proof)
            return dict(probes=2*step+1, proof=proof)
        proof = branch.add(z, z*z-k*n)
        if proof:
            verify(n, proof)
            return dict(probes=2*step+2, proof=proof)
    return dict(probes=2*WIDTH, proof=None)


def run():
    for bits, group, index, n in cohort(TAG, CASES_PER_GROUP, SIZES):
        status, cursor, state = checkpoint(n)
        row = dict(n=n, bits=bits, group=group, index=index, status=status, cursor=cursor)
        if status == 'stalled':
            live = sorted(q for q, count in state.large.items() if count == 1)[:32]
            scores = {}
            for k in ALTERNATIVES:
                xs = block(n, k, 0, WIDTH)
                scores[str(k)] = dict(ease=ease_score(n, k, xs), **repair_score(n, k, xs, live))
            row['scores'] = scores
            row['ease'] = max(scores, key=lambda k: scores[k]['ease'])
            row['agent'] = agent_choice(scores)
            row['ordinary'] = one_stream(state, 1, cursor, 2*WIDTH)
            row['shared'] = {str(k): shared_streams(state, cursor, k) for k in ALTERNATIVES}
            row['isolated'] = {str(k): one_stream(state, k, 0, WIDTH) for k in ALTERNATIVES}
        elif status == 'prefix-split':
            verify(n, state)
            row['proof'] = state
        print(json.dumps(row), flush=True)


def summarize(rows):
    counts = Counter()
    for row in rows:
        counts[row['status']] += 1
        if row['status'] != 'stalled':
            verify(row['n'], row.get('proof'))
            continue
        ordinary = row['ordinary']
        verify(row['n'], ordinary['proof'])
        short_ordinary = bool(ordinary['proof']) and ordinary['probes'] <= WIDTH
        wins = {'ordinary': bool(ordinary['proof'])}
        counts['ordinary_probes'] += ordinary['probes']
        for k, shared in row['shared'].items():
            isolated = row['isolated'][k]
            verify(row['n'], isolated['proof'])
            verify(row['n'], shared['proof'])
            if short_ordinary or isolated['proof']:
                assert shared['proof']
        for arm in ('ease', 'agent'):
            k = row[arm]
            shared = row['shared'][k]
            wins[arm] = bool(shared['proof'])
            counts[arm+'_probes'] += shared['probes']
            if wins[arm] and not (short_ordinary or row['isolated'][k]['proof']):
                counts[arm+'_pool_only'] += 1
        wins['menu'] = any(a['proof'] for a in row['shared'].values())
        for arm, won in wins.items():
            counts[arm] += int(won)
        for other in ('ease', 'ordinary'):
            counts['agent_gain_vs_'+other] += int(wins['agent'] and not wins[other])
            counts['agent_loss_vs_'+other] += int(wins[other] and not wins['agent'])
        counts['distinct_choices'] += int(row['agent'] != row['ease'])
    return dict(counts)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--summarize', type=Path)
    args = parser.parse_args()
    if args.summarize:
        rows = [json.loads(l) for l in args.summarize.read_text().splitlines()]
        assert len(rows) == len({row['n'] for row in rows}) == 2*len(SIZES)*CASES_PER_GROUP
        for bits in SIZES:
            print(bits, summarize([row for row in rows if row['bits'] == bits]))
        print('original sizes', summarize([row for row in rows if row['bits'] in (36, 40)]))
        print('all', summarize(rows))
    else:
        run()
