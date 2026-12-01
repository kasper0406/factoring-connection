"""Small public rules trained on verified divisors and per-attempt CPU costs."""
import csv
from collections import defaultdict
from dataclasses import dataclass, asdict
import json
from pathlib import Path
from statistics import mean
import sys
from trial import NAMES, SIZES, catalogue, index, symbol

ARMS = range(len(NAMES))
MODULI = (3,4,5,8,12,24)


@dataclass
class Datum:
    n: int
    hits: list
    ns: list
    signs: list

    @property
    def size(self):
        return self.n.bit_length()


def read_rows(path):
    by_n = {}
    with path.open() as fp:
        for line in csv.DictReader(fp):
            n,arm = int(line["n"]),int(line["arm"])
            row = by_n.setdefault(n,Datum(n,[None]*4,[None]*4,[None]*4))
            assert row.hits[arm] is None
            f = int(line["factor"])
            row.hits[arm] = int(1<f<n)
            row.ns[arm] = int(line["cpu_ns"])
            row.signs[arm] = int(line["jacobi"])
    assert all(None not in d.hits for d in by_n.values())
    return list(by_n.values())


def group(n,mod,sign):
    return f"{n.bit_length()}/{n%mod}/{sign}"


def train(rows,mod,characters,shrink):
    tables = defaultdict(lambda:[[0,0,0] for _ in ARMS])
    totals = {s:[[0,0,0] for _ in ARMS] for s in SIZES}
    for r in rows:
        for a in ARMS:
            sign = r.signs[a] if characters else 0
            key = group(r.n,mod,sign)
            for v in (tables[key][a],totals[r.size][a]):
                v[0]+=r.hits[a]
                v[1]+=r.ns[a]
                v[2]+=1
    baselines = {s:[h/t for h,t,_ in vs] for s,vs in totals.items()}
    scores = {}
    for key,arms in tables.items():
        size = int(key.split("/")[0])
        rates = []
        for a,(h,t,count) in enumerate(arms):
            h0,t0,count0 = totals[size][a]
            rates.append((h+shrink*h0/count0)/(t+shrink*t0/count0) if count else baselines[size][a])
        scores[key] = rates
    return dict(mod=mod,characters=characters,shrink=shrink,scores=scores,
                defaults={str(s):v for s,v in baselines.items()})


def argmax(values):
    return max(ARMS,key=values.__getitem__)


def choose(model,n,signs):
    default = model["defaults"][str(n.bit_length())]
    if not model["characters"]:
        return argmax(model["scores"].get(group(n,model["mod"],0),default))
    return argmax([model["scores"].get(group(n,model["mod"],signs[a]),default)[a] for a in ARMS])


def score(model,rows):
    times = dict.fromkeys(SIZES,0)
    hits = dict.fromkeys(SIZES,0)
    for r in rows:
        a = choose(model,r.n,r.signs)
        hits[r.size]+=r.hits[a]
        times[r.size]+=r.ns[a]
    # Per-size validation rate normalized by the best training fixed rate.
    return mean(hits[s]/times[s]/max(model["defaults"][str(s)]) for s in SIZES)


def fit(train_path,val_path,out):
    rows, val = read_rows(train_path),read_rows(val_path)
    controls = {str(s):argmax([sum(r.hits[a] for r in rows if r.size==s)/
                               sum(r.ns[a] for r in rows if r.size==s) for a in ARMS]) for s in SIZES}
    models = []
    for mod in MODULI:
        for chars in (False,True):
            for shrink in (64,512):
                model = train(rows,mod,chars,shrink)
                models.append((score(model,val),mod,chars,shrink,model))
    winner=max(models,key=lambda row:row[0])
    residue=max((m for m in models if not m[2]),key=lambda row:row[0])
    out.write_text(json.dumps(dict(fixed=controls,model=winner[-1],residue=residue[-1],
        validation=[list(m[:4]) for m in models]),indent=2)+'\n')


if __name__=="__main__":
    fit(*map(Path,sys.argv[1:]))
