"""Check the frozen choices and summarize the CPU and relation measurements."""

from collections import defaultdict
import json
from math import prod, sqrt
from pathlib import Path

from gmpy2 import is_prime

DATA = Path(__file__).resolve().parent.parent/'raw'/'smoothenum'


def rows(name):
    return [json.loads(line) for line in (DATA/name).read_text().splitlines()]


def compare():
    pilot = defaultdict(dict)
    for row in rows('rsa_formula_pilot.jsonl'):
        pilot[row['case']][row['scale']] = row
    choices = json.loads((DATA/'rsa_formula_blind_choices.json').read_text())
    trials = defaultdict(dict)
    for row in rows('rsa_formula_eval.jsonl'):
        trials[row['case'], row['rep']][row['scale']] = row
    assert len(trials) == 25 and len(pilot) == len(choices) == 23
    for (name, rep), arms in trials.items():
        prefix = pilot[name]
        default = arms[100]
        assert set(arms) == set(prefix) == {80, 100, 125}
        assert len({r['seed'] for r in arms.values()}) == 1 and default['seed'] != prefix[100]['seed']
        agent = choices[default['mask']]
        cheap = max((100, 80, 125), key=lambda k: (prefix[k]['usable'], prefix[k]['partial']))
        w = 0.20 if default['bits'] < 240 else 0.08
        score = {k: p['usable'] + w*p['partial'] for k, p in prefix.items()}
        variance = {k: p['usable'] + w*w*p['partial'] for k, p in prefix.items()}
        best = max(score, key=score.get)
        predicted = best if score[best]-score[100] >= 0.75*sqrt(variance[best]+variance[100]) else 100
        assert predicted == agent
        for a in arms.values():
            if not a['limit']:
                assert len(a['factors']) == 2 and all(map(is_prime, a['factors'])) and prod(a['factors']) == a['n']
            else:
                assert a['polys'] == a['limit'] and not a['factors']
        metric = 'cpu' if not default['limit'] else 'usable'
        oracle = (min if metric == 'cpu' else max)(arms, key=lambda k: arms[k][metric])
        yield dict(bits=default['bits'], name=name, rep=rep, choice=agent, cheap_choice=cheap,
                   stock=default[metric], simple=arms[cheap][metric], agent=arms[agent][metric],
                   best=arms[oracle][metric], pilot_cpu=sum(p['cpu'] for p in prefix.values()),
                   agent_cpu=arms[agent]['cpu'], stock_cpu=default['cpu'])


if __name__ == '__main__':
    result = list(compare())
    groups = defaultdict(list)
    for row in result:
        label = 'RSA-100' if row['name']=='rsa100' else str(row['bits'])
        groups[label].append(row)
        if label=='RSA-100':
            print('RSA-100 seed', row['rep'], row)
    for label, trials in groups.items():
        fields = ('stock', 'simple', 'agent', 'best', 'agent_cpu', 'stock_cpu')
        totals = {key: round(sum(r[key] for r in trials), 3) for key in fields}
        # One pilot decision for RSA-100 is reused on its three holdout seeds.
        pilot_cpu = sum({r['name']:r['pilot_cpu'] for r in trials}.values())
        print(label, len(trials), totals, 'pilot_cpu',round(pilot_cpu,3))
