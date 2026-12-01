"""Summarize audited timed runs at common wall-clock and core-CPU checkpoints."""

import argparse
import hashlib
import json
from pathlib import Path
import re

from bench_rsa120_budget import ARMS, read_json
from rsa120_rows import Rows


def latest_snapshot(events, field, cutoff):
    eligible = [e for e in events if e['event'] in ('progress','applied','end') and e[field]<=cutoff]
    if not eligible:
        return {}
    last = eligible[-1]
    return dict(recorded=last[field], **last['stats'])


def common_q_prefix(work, logs, results, candidates):
    ordinary = {}
    for arm, events in logs.items():
        field = results[arm]['poly']
        ordinary[arm] = {e['q']:e for e in events if e['event']=='sieve' and e['poly']==field
                         and e['nq'] is None and not e['partial']}
    q = 600000
    while all(q in jobs for jobs in ordinary.values()):
        q += 2000
    assert q > 600000
    counts = {}
    for arm, jobs in ordinary.items():
        rows = Rows(candidates['choices'][results[arm]['poly']]['bad'])
        selected = [jobs[start] for start in range(600000,q,2000)]
        rows.ingest([work/arm/e['file'] for e in selected])
        counts[arm] = dict(**rows.stats(), native_cpu=sum(e['native_cpu'] for e in selected))
    return dict(q0=600000, q1_exclusive=q, arms=counts)


def report(work, trace=None):
    logs = {a:[json.loads(line) for line in (work/a/'log.jsonl').read_text().splitlines()]
            for a in ARMS}
    common_cpu = min(events[-1]['total_cpu'] for events in logs.values())
    results = {}
    for arm, events in logs.items():
        final = read_json(work/'audits'/arm/'result.json')
        assert events[-1]['event']=='end'
        assert final['stats']['raw'] == events[-1]['stats']['raw'] + final['terminal_rows_recovered']
        geometry = {}
        for e in events:
            if e['event']=='sieve':
                key=f"{e['poly']}-I{e['region']}"
                geometry[key] = geometry.get(key,0)+e['native_cpu']
        applied = {e['stage']:e for e in events if e['event']=='applied'}
        replay = {}
        for e in events:
            if e['event']!='observation':
                continue
            scores = e['scores']
            best = max(scores, key=lambda k:(scores[k]['usable_per_cpu'],scores[k]['unique_per_cpu']))
            selection = applied[e['stage']]
            if arm=='automatic':
                assert best == str(selection['selected'])
            replay[e['stage']] = dict(automatic_on_same_pilot=best, applied=selection['selected'],
                                      observation_s=e['elapsed'], application_s=selection['elapsed'])
        final.update(
            total_cpu=events[-1]['total_cpu'],
            native_cpu_by_configuration=geometry,
            same_pilot_replay=replay,
            earlier_wall={str(t):latest_snapshot(events,'elapsed',t) for t in (300,600,900,1200,1500)},
            common_cpu_snapshot=latest_snapshot(events,'total_cpu',common_cpu),
        )
        with (work/'audits'/arm/'input.rels').open('rb') as native_rows:
            final['emitted_rows_sha256'] = hashlib.file_digest(native_rows, 'sha256').hexdigest()
        results[arm]=final
    if trace is not None:
        with trace.open('w') as stream:
            for event in sorted((dict(arm=a, **event) for a in ARMS for event in logs[a]),
                                key=lambda e: e['elapsed']):
                stream.write(json.dumps(event, separators=(',', ':'))+'\n')
    times = re.findall(r'Total cpu/elapsed time .*?:\s*([\d.]+)/([\d.]+)', (work/'poly.log').read_text())
    poly_cpu, poly_wall = map(float, times[-1])
    decisions = {p.name.removesuffix('.decision.json'):read_json(p)
                 for p in sorted((work/'agent').glob('*.decision.json'))}
    candidates = read_json(work/'candidates.json')
    return dict(start=read_json(work/'start.json'), polynomial_search_cpu=poly_cpu,
                polynomial_search_wall=poly_wall, preparation=candidates, agent_decisions=decisions,
                common_cpu=common_cpu, arms=results, common_q_prefix=common_q_prefix(work,logs,results,candidates))


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('work',type=Path)
    parser.add_argument('--trace',type=Path,help='write every logged observation, native unit and decision as JSONL')
    args=parser.parse_args()
    print(json.dumps(report(args.work,args.trace),indent=2))
