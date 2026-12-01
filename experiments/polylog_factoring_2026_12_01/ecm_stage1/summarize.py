"""Summarize interleaved stage-one timings with the input as the sampling unit."""
from collections import Counter, defaultdict
from math import exp, log
from pathlib import Path
from random import Random
from statistics import median
import csv
import json
import sys


def summarize(path):
    with (path/'timings.csv').open() as f:
        rows=list(csv.DictReader(f))
    table=defaultdict(list)
    for row in rows:
        cell=int(row['bound']),int(row['bits'])
        for timer in ('cpu_ns','wall_ns'):
            table[cell,int(row['case']),row['arm'],timer].append(int(row[timer]))
    med={k:median(v) for k,v in table.items()}
    cells=sorted({k[0] for k in med})
    cases=sorted({k[1] for k in med})
    arms=('flat','lucas','prac')
    metrics={}
    for timer in ('cpu_ns','wall_ns'):
        for control in arms:
            logs=[[log(med[c,i,'packed',timer]/med[c,i,control,timer]) for i in cases] for c in cells]
            values=[v for cell in logs for v in cell]
            rng=Random(989921)
            boot=sorted(exp(median([v for cell in logs for v in rng.choices(cell,k=len(cell))])) for _ in range(5000))
            metrics[f'packed/{control} {timer}']={
                'median_ratio':exp(median(values)),'ci95':[boot[124],boot[4874]],
                'faster_cases':sum(v<0 for v in values)}
    cell_stats=[]
    for c in cells:
        entry={'bound':c[0],'bits':c[1]}
        for arm in ('flat','packed','prac','lucas'):
            entry[arm+'_ms']=median(med[c,i,arm,'cpu_ns'] for i in cases)/1e6
        entry['paired_pct_lower']=100*(1-exp(median(log(med[c,i,'packed','cpu_ns']/med[c,i,'flat','cpu_ns']) for i in cases)))
        cell_stats.append(entry)
    checks=json.loads((path/'checks.json').read_text())
    matches=Counter()
    failures=[]
    for c in checks:
        actual=c['arms']
        matches[c['kind']+' cases']+=1
        if len(set(map(tuple,actual.values())))==1:
            matches[c['kind']+' four-way agreements']+=1
        if c['expected'] is not None:
            matches[c['kind']+' oracles']+=1
            if all(ans==c['expected'] for ans in actual.values()):
                matches[c['kind']+' four-way oracle agreement']+=1
            else:
                failures.append({k:c[k] for k in ('kind','bound','case','expected','arms')})
            f=c['expected'][0]
            status='finite' if f==1 else 'all' if f==int(c['n']) else 'proper'
            matches[c['kind']+' oracle '+status]+=1
    return {'timing_rows':len(rows),'comparison':metrics,'cells':cell_stats,
            'checks':matches,'oracle_disagreements':failures}


if __name__=='__main__':
    print(json.dumps(summarize(Path(sys.argv[1])),indent=2))
