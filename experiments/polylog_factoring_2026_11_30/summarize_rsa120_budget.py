"""Summarize audited timed runs at common wall-clock and core-CPU checkpoints."""

import argparse
import json
from pathlib import Path

from bench_rsa120_budget import ARMS, read_json


def latest_snapshot(events, field, cutoff):
    eligible = [e for e in events if e['event'] in ('progress','applied','end') and e[field]<=cutoff]
    if not eligible:
        return {}
    last = eligible[-1]
    return dict(recorded=last[field], **last['stats'])


def report(work):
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
        final.update(
            total_cpu=events[-1]['total_cpu'],
            native_cpu_by_configuration=geometry,
            earlier_wall={str(t):latest_snapshot(events,'elapsed',t) for t in (300,600,900,1200,1500)},
            common_cpu_snapshot=latest_snapshot(events,'total_cpu',common_cpu),
        )
        results[arm]=final
    return dict(common_cpu=common_cpu, arms=results)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('work',type=Path)
    args=parser.parse_args()
    print(json.dumps(report(args.work),indent=2))
