"""Verify native rows and summarize the fixed-budget and withheld polynomial comparisons."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import statistics

from audit_rsa120_budget import all_nullity, native
from bench_one_shot_pilot import candidates, LABELS, BUDGET
from bench_rsa120_budget import read_json, write_json
from rsa120_rows import Rows


def audit(lib, case):
    trial = case/'trial'
    info, costs = (read_json(trial/f) for f in ('setup.json','costs.json'))
    cfg = info['cfg']
    limits = tuple(int(cfg['lim'+side]) for side in ('0','1'))
    lpb = tuple(int(cfg['lpb'+side]) for side in ('0','1'))
    settings = (case/'poly'/f"c{info['digits']}.parameters_snapshot.0").read_text()
    keep = int(re.search(r'^tasks.filter.purge.keep = (\d+)$',settings,re.M)[1])
    polynomials = candidates(lib,case/'poly',info['digits'])
    trace = [json.loads(line) for line in (trial/'events.jsonl').read_text().splitlines()]
    jobs = [e for e in trace if e['event']=='sieve']
    lock = next(i for i,e in enumerate(trace) if e['event']=='locked')
    assert all(e.get('phase') not in ('ordinary','withheld') for e in trace[:lock])
    choice = costs['choice']
    report = dict(**info,**costs,arms={},withheld={},ordinary_prefix={})
    ordinary = {arm:[j for j in jobs if j['arm']==arm and j['phase']=='ordinary'] for arm in ('default','pilot')}
    q0 = int(cfg['qmin'])
    step = int(cfg['qrange'])
    prefix_length = min(sum(not j['partial'] for j in group) for group in ordinary.values())
    report['ordinary_prefix'].update(q0=q0,q1_exclusive=q0+prefix_length*step)
    manifest = case/'candidates'
    manifest.mkdir(exist_ok=True)
    for arm,label in (('default','A'),('pilot',choice)):
        poly = polynomials[label]
        polys = [poly['obj'].get_polynomial(i) for i in (0,1)]
        shutil.copyfile(poly['path'],manifest/(label+'.poly'))
        keep_jobs = [j for j in jobs if j['arm']==arm and j['poly']==label]
        out = trial/('audit-'+arm)
        out.mkdir(exist_ok=True)
        src = out/'input.rels'
        with src.open('wb') as dest:
            for j in keep_jobs:
                with (trial/j['path']).open('rb') as stream:
                    for line in stream:
                        if line.strip() and line.endswith(b'\n') and not line.startswith(b'#'):
                            dest.write(line)
        rows = Rows(poly['bad'],limits=limits)
        high = []
        rows.ingest([src],polys=polys,higher_rows=high)
        nullity = all_nullity(rows,high)
        filtered = native(lib,case,arm,label,src,rows.raw,lpb,keep)
        assert filtered['unique']==len(rows.seen)
        with src.open('rb') as f:
            digest = hashlib.file_digest(f,'sha256').hexdigest()
        report['arms'][arm] = dict(poly=label,**rows.stats(),all_large_nullity=nullity,
                                   purge=filtered,rows_sha256=digest)
        assert abs(costs['final_cpu'][arm]-BUDGET)<.15
        del high,rows
        prefix = ordinary[arm][:prefix_length]
        assert [j['q'] for j in prefix]==list(range(q0,q0+prefix_length*step,step))
        assert all(not j['partial'] for j in prefix)
        sub = Rows(poly['bad'],limits=limits)
        sub.ingest([trial/j['path'] for j in prefix])
        report['ordinary_prefix'][arm]=dict(**sub.stats(),native_cpu=sum(j['native_cpu'] for j in prefix))
    if choice=='A':
        pr=report['ordinary_prefix']
        assert pr['default']['usable']==pr['pilot']['usable'] and pr['default']['unique']==pr['pilot']['unique']
    for label in LABELS:
        poly=polynomials[label]
        windows=[j for j in jobs if j['phase']=='withheld' and j['poly']==label]
        assert len(windows)==4 and all(not j['partial'] and j['nq']==128 for j in windows)
        rows=Rows(poly['bad'],limits=limits)
        polys=[poly['obj'].get_polynomial(i) for i in (0,1)]
        samples=[]
        for j in windows:
            path=trial/j['path']
            assert len(re.findall(rb'# Now sieving side-1 q=(\d+);',path.read_bytes()))==128
            before=rows.usable
            rows.ingest([path],polys=polys)
            samples.append(dict(start=j['q'],native_cpu=j['native_cpu'],new_usable=rows.usable-before))
        cpu=sum(j['native_cpu'] for j in windows)
        report['withheld'][label]=dict(**rows.stats(),native_cpu=cpu,usable_per_cpu=rows.usable/cpu,windows=samples)
    report['withheld_best'] = max(LABELS,key=lambda k:report['withheld'][k]['usable_per_cpu'])
    report['unique_pilot_choice'] = max(LABELS,key=lambda k:costs['selector'][k]['unique_per_cpu'])
    write_json(trial/'audited.json',report)
    return report


def summarize(reports):
    pairs=[(r['arms']['default']['usable'],r['arms']['pilot']['usable']) for r in reports]
    default=sum(x for x,y in pairs)
    pilot=sum(y for x,y in pairs)
    gains=[y/x-1 for x,y in pairs]
    wins=sum(y>x for x,y in pairs)
    held=[r['withheld'] for r in reports]
    # Equal weight for each independent input in the withheld rate comparison.
    selected_rates=[h[r['choice']]['usable_per_cpu']/h['A']['usable_per_cpu'] for r,h in zip(reports,held)]
    oracle_rates=[h[r['withheld_best']]['usable_per_cpu']/h['A']['usable_per_cpu'] for r,h in zip(reports,held)]
    unique_rates=[h[r['unique_pilot_choice']]['usable_per_cpu']/h['A']['usable_per_cpu'] for r,h in zip(reports,held)]
    return dict(inputs=len(pairs),cpu_budget=BUDGET,default_usable=default,pilot_usable=pilot,
                wins=wins,ties=sum(y==x for x,y in pairs),pooled_gain=pilot/default-1,
                mean_case_gain=statistics.mean(gains),median_case_gain=statistics.median(gains),
                withheld_mean_gain=statistics.mean(selected_rates)-1,
                withheld_unique_rule_mean_gain=statistics.mean(unique_rates)-1,
                hindsight_mean_gain=statistics.mean(oracle_rates)-1,
                extension_trigger=len(reports)==6 and wins>=4 and 100*pilot>=102*default)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('cado_lib',type=Path)
    cli.add_argument('case_folder',type=Path)
    a=cli.parse_args()
    result=audit(a.cado_lib.resolve(),a.case_folder.resolve())
    print(result['case'],result['choice'],result['arms']['default']['usable'],result['arms']['pilot']['usable'])
