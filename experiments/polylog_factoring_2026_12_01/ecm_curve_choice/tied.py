"""Second panel for the four published alpha leaders in twisted Edwards form."""
from collections import Counter
from fractions import Fraction as F
import csv
import json
import os
from pathlib import Path
import sys

from confirm import run
from curves import curve, COUNT
from isogenies import LABELS
from policy import fit
from trial import Engine, index, inputs, record

DOMAIN = "four-published-curves-v1"


def panel():
    order = [F(l.split()[0]) for l in Path(__file__).with_name("edwards_points.txt").read_text().splitlines()]
    aligned = [[None]*COUNT for _ in LABELS]
    rows = Path(__file__).with_name("four_curves.txt").read_text().splitlines()
    for row in rows:
        label,g,a,x,degree,_ = row.split()
        g,a,x = map(F,(g,a,x))
        assert int(degree) in (1,2,4,8,16)
        aligned[int(label)-1][order.index(g)] = curve(a,x,g*(g*g-1))
    assert all(None not in arm for arm in aligned)
    # Distinct underlying curves per family on a given n in the selection test.
    # Across inputs every family still draws uniformly from its 12 curves.
    rotated = [arm[shift:]+arm[:shift] for arm,shift in zip(aligned,(0,3,6,9))]
    return aligned,rotated


def matched(so,out,raw=None):
    engine=Engine(so,panel()[0])
    result={}
    for size in (44,56,68):
        result[size]=Counter()
    samples = []
    for n,p,q in inputs("test",count=1000,domain="matched-isogeny-control-v1"):
        rows=[engine.evaluate(n,a,index(n)) for a in range(4)]
        factors=[d for d,_ in rows]
        samples.append([n,index(n),*factors])
        assert all(d in (1,p,q,n) for d in factors)
        ctr=result[n.bit_length()]
        ctr["inputs"]+=1
        ctr["all_outcomes_agree"]+=len(set(factors))==1
        ctr["all_hit_indicators_agree"]+=len({1<d<n for d in factors})==1
        ctr["at_least_one_proper_factor"]+=any(1<d<n for d in factors)
    if raw is not None:
        with raw.open("w") as fp:
            writer = csv.writer(fp,lineterminator="\n")
            writer.writerow(["n","curve",*LABELS])
            writer.writerows(samples)
    out.write_text(json.dumps(result,indent=2)+'\n')


if __name__=="__main__":
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    so,work,results=map(Path,sys.argv[2:])
    if sys.argv[1]=="fit":
        engine = Engine(so,panel()[1])
        for phase in ("train","validation"):
            record(engine,phase,work/f"tied-{phase}.csv",DOMAIN)
        fit(work/"tied-train.csv",work/"tied-validation.csv",results/"tied-frozen.json")
    elif sys.argv[1]=="test":
        run(so,results/"tied-frozen.json",work/"tied-test.csv",panel()[1],DOMAIN)
        matched(so,results/"matched.json",work/"matched.csv")
    else:
        raise ValueError("use fit or test")
