"""Paired held-out throughput, with bootstrap resampling at the modulus level."""
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path
import sys

import numpy as np


def load(path):
    cases = defaultdict(dict)
    opener = gzip.open if path.suffix==".gz" else open
    with opener(path,"rt") as fp:
        for r in csv.DictReader(fp):
            n, f = int(r["n"]),int(r["factor"])
            assert n%f==0 and r["method"] not in cases[n]
            cases[n][r["method"]] = (int(1<f<n),int(r["cpu_ns"]),int(r["arm"]),int(r["stage"]))
    return cases


def analyze(path):
    cases = load(path)
    sizes = sorted({n.bit_length() for n in cases})
    methods = sorted(next(iter(cases.values())))
    assert all(sorted(d)==methods for d in cases.values())
    arr = [np.array([[v[a] for a in methods] for n,v in cases.items() if n.bit_length()==b],
                    dtype=np.int64) for b in sizes]
    def stats(a):
        return {m:dict(hits=int(a[:,i,0].sum()),cpu_s=float(a[:,i,1].sum()/1e9),
                       factors_per_cpu_hour=float(a[:,i,0].sum()*3.6e12/a[:,i,1].sum()),
                       choices=np.bincount(a[:,i,2],minlength=4).tolist()) for i,m in enumerate(methods)}
    summary = {str(b):stats(group) for b,group in zip(sizes,arr)}
    summary["pooled"] = stats(np.concatenate(arr))
    ids = [methods.index(a) for a in ("model","fixed","mix")]
    rng = np.random.default_rng(21513676)
    chunk = 24
    # Each bootstrap draw uses the same resampled cases for all policies.
    results = defaultdict(list)
    for _ in range(125):
        pooled = 0
        for b,a in zip(sizes,arr):
            pair = a[:,ids,:2]
            draw = rng.integers(0,len(a),size=(chunk,len(a)))
            totals = pair[draw].sum(axis=1)
            pooled = pooled+totals
            results[str(b)].append(totals)
        results["pooled"].append(pooled)
    intervals={}
    for b,blocks in results.items():
        boot = np.concatenate(blocks)
        rate = boot[:,:,0]/boot[:,:,1]
        ratios=rate[:,0,None]/rate[:,1:]
        intervals[b] = {k:np.quantile(ratios[:,i],[.025,.975]).tolist()
                        for i,k in enumerate(("model/fixed","model/mix"))}
    return dict(inputs={str(b):len(a) for b,a in zip(sizes,arr)},stats=summary,
                bootstrap95=intervals,discordant={str(b):{
                    "model_only":int(((a[:,ids[0],0]==1)&(a[:,ids[1],0]==0)).sum()),
                    "fixed_only":int(((a[:,ids[0],0]==0)&(a[:,ids[1],0]==1)).sum())}
                    for b,a in zip(sizes,arr)})


if __name__=="__main__":
    print(json.dumps(analyze(Path(sys.argv[1])),indent=2))
