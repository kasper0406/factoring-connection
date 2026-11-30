"""Verify the saved certificates and compare choices against paired continuations."""

from collections import Counter
import json
from math import gcd, log
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parent.parent / 'raw' / 'smoothenum'
HELDOUT = 'stalled-blocks-heldout-v1'
ARMS = ('continue', 'ease', 'repair', 'agent', 'hindsight')


def agent_choice(options, repair_options=None):
    # Match both the precision and the order of the printed features.
    if repair_options is None:
        repair_options = options
    repair = {k: round(a['repair'], 3) for k, a in repair_options.items()}
    ease = {k: round(a['ease'], 3) + 0.4*(k == '1') for k, a in options.items()}
    if max(repair.values()) == 0:
        return max(options, key=ease.get)
    return max(options, key=lambda k: ease[k] + 1.5*log(repair[k]) if repair[k] else -float('inf'))


def verify(n, proof):
    if proof is None:
        return
    d = proof['factor']
    assert 1 < d < n and n % d == 0
    if proof.get('direct'):
        assert gcd(proof['x'], n) == d
    else:
        x, y = proof['x'], proof['y']
        assert (x*x-y*y) % n == 0 and gcd(x-y, n) == d


def summarize(rows, locked):
    print('status', dict(Counter(row['status'] for row in rows)))
    totals = {arm: Counter() for arm in ARMS}
    timings = {arm: [] for arm in ARMS}
    pair = Counter()
    for row in rows:
        verify(row['n'], row.get('proof'))
        if row['status'] != 'stalled':
            continue
        options = row['options']
        for option in options.values():
            verify(row['n'], option['proof'])
        chosen = agent_choice(options)
        if row['tag'] == HELDOUT:
            assert locked[row['case']] == int(chosen)
        choices = dict(
            agent=chosen,
            ease=max(options, key=lambda k: options[k]['ease']),
            repair=max(options, key=lambda k: options[k]['repair']),
            hindsight=min(options, key=lambda k: (options[k]['proof'] is None, options[k]['probes'])),
        )
        choices['continue'] = '1'
        pair[bool(options[chosen]['proof']), bool(options[choices['ease']]['proof'])] += 1
        for arm, k in choices.items():
            a = options[k]
            hit = a['proof'] is not None
            baseline_hit = options['1']['proof'] is not None
            totals[arm].update(hits=int(hit), direct=int(hit and a['proof'].get('direct', False)),
                               wins=int(hit and not baseline_hit), losses=int(baseline_hit and not hit),
                               probes=a['probes'], stays=int(k=='1'))
            cost = a['replay_ns']
            for feature in ('ease', 'repair'):
                if arm in (feature, 'agent'):
                    cost += sum(option[feature+'_ns'] for option in options.values())
            timings[arm].append(cost)
    for arm in ARMS:
        print(arm, dict(totals[arm]), 'median ms', round(median(timings[arm])/1e6, 3))
    print('agent x ease', pair)



def unmatched_checkpoint_control(rows):
    # Each recipient keeps its own ease scores. Average over all other donor
    # checkpoints in its bit-length and prime-residue group, weighting each
    # recipient equally. This was an exploratory control after the main replay.
    stalled = [r for r in rows if r['status'] == 'stalled']
    expected = 0
    for row in stalled:
        group = row['case'].rsplit('-', 1)[0]
        donors = [d for d in stalled if d['n'] != row['n'] and d['case'].rsplit('-', 1)[0] == group]
        solved = 0
        for donor in donors:
            k = agent_choice(row['options'], donor['options'])
            solved += row['options'][k]['proof'] is not None
        expected += solved / len(donors)
    return expected


if __name__ == '__main__':
    with (DATA / 'stalled_block_replays.jsonl').open() as f:
        rows = [json.loads(line) for line in f]
    locked = json.loads((DATA / 'stalled_block_blind_choices.json').read_text())
    assert len({row['n'] for row in rows}) == len(rows) == 200
    primary = [row for row in rows if row['tag'] == HELDOUT]
    assert set(locked) == {row['case'] for row in primary if row['status'] == 'stalled'}
    print('Initial held-out cohort')
    summarize(primary, locked)
    print('Four further cohorts')
    further = [row for row in rows if row['tag'] != HELDOUT]
    summarize(further, locked)
    print('expected solves after swapping repair scores', round(unmatched_checkpoint_control(further), 2))
