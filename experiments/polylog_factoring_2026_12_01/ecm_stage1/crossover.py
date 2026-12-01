"""Same-process, symmetric crossover for the grouped vs ordinary chains."""
from collections import defaultdict
from math import exp, log
from pathlib import Path
from random import Random
from statistics import median
import csv
import json
import os
import subprocess
import sys

from measure import BOUNDS, SIZES, seeded, prime, curve


def measure(root,output):
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    order=seeded("stage1-crossover-order-v1")
    cases=[(bound,bits,i) for bound in BOUNDS for bits in SIZES for i in range(8)]
    order.shuffle(cases)
    with output.open('w') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(['bound','bits','case','block','pos','arm','cpu_ns','wall_ns'])
        for bound,bits,i in cases:
            rng=seeded("stage1-crossover-input-v1",bound,bits,i)
            p,q=prime(bits//2,rng),prime(bits//2,rng)
            assert p!=q
            a,x=curve(p*q,rng)
            first,second=('flat','packed') if i%2 else ('packed','flat')
            names=(first,second,second,first)
            tapes=[root/'plans'/f'{bound}-{name}.bin' for name in (first,second)]
            result=subprocess.run([root/'bench',tapes[0],str(bound),str(p*q),str(a),str(x),'52',tapes[1]],
                                  check=True,capture_output=True,text=True)
            rows=[tuple(map(int,line.split())) for line in result.stdout.splitlines()]
            assert len(rows)==52 and len({row[2:] for row in rows})==1
            for j,(cpu,wall,_,_) in enumerate(rows[4:]):
                writer.writerow([bound,bits,i,j//4,j%4,names[j%4],cpu,wall])


def aggregate(path):
    vals=defaultdict(list)
    with path.open() as f:
        for r in csv.DictReader(f):
            for timer in ('cpu_ns','wall_ns'):
                key=tuple(int(r[k]) for k in ('bound','bits','case','block'))+(timer,r['arm'])
                vals[key].append(int(r[timer]))
    result={}
    for timer in ('cpu_ns','wall_ns'):
        cells=defaultdict(list)
        for bound in BOUNDS:
            for bits in SIZES:
                for i in range(8):
                    logs=[]
                    for b in range(12):
                        key=(bound,bits,i,b,timer)
                        # Difference of the average log times in a symmetric block.
                        logs.append(sum(map(log,vals[key+('packed',)]))/2-sum(map(log,vals[key+('flat',)]))/2)
                    cells[bound,bits].append(median(logs))
        overall=[x for cell in cells.values() for x in cell]
        rng=Random(789222)
        boot=sorted(exp(median([v for cell in cells.values() for v in rng.choices(cell,k=len(cell))]))
                    for _ in range(10000))
        result[timer]=dict(median_ratio=exp(median(overall)),ci95=[boot[249],boot[9749]],
                           faster_cases=sum(x<0 for x in overall),
                           cell_pct_lower={f'{b}/{s}':100*(1-exp(median(x))) for (b,s),x in cells.items()})
    return result


if __name__=='__main__':
    root,out=map(lambda s:Path(s).resolve(),sys.argv[1:])
    path=out/'crossover.csv'
    measure(root,path)
    (out/'crossover.json').write_text(json.dumps(aggregate(path),indent=2)+'\n')
