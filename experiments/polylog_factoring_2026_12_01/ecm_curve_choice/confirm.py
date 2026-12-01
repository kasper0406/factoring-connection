"""Direct timed holdout with independent policy calls, including selection cost."""
from collections import Counter
import csv
from hashlib import blake2s
import json
import os
from pathlib import Path
from random import Random
import sys
from time import process_time_ns

from trial import Engine, NAMES, inputs, index, symbol
from policy import choose


def mixture(n):
    return blake2s(n.to_bytes((n.bit_length()+7)//8,"little"),person=b"ecm-arm",digest_size=1).digest()[0]%4


def decide(method,n,i,engine,frozen):
    if method.startswith("arm"):
        return int(method[-1])
    if method=="fixed":
        return frozen["fixed"][str(n.bit_length())]
    if method=="mix":
        return mixture(n)
    model = frozen[method]
    signs = [symbol(arm[i],n) for arm in engine.catalogue] if model["characters"] else None
    return choose(model,n,signs)


def run(so,locked,out,curves=None,domain="public-ecm-choice-v1"):
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    engine = Engine(so,curves)
    data = json.loads(locked.read_text())
    order = Random("public-ecm-holdout-timings-v1")
    methods = ["model","residue","fixed","mix"]+[f"arm{a}" for a in range(4)]
    with out.open("w") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(["n","method","arm","curve","factor","stage","cpu_ns"])
        for n,p,q in inputs("test",domain=domain):
            order.shuffle(methods)
            known = {}
            for method in methods:
                t = process_time_ns()
                i = index(n)
                a = decide(method,n,i,engine,data)
                d,stage = engine.evaluate(n,a,i)
                if not (1<=d<=n and n%d==0):
                    raise ValueError("invalid divisor")
                duration = process_time_ns()-t
                assert d in (1,p,q,n)
                assert known.setdefault(a,(d,stage))==(d,stage)
                writer.writerow([n,method,a,i,d,stage,duration])


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
