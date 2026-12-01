"""Search differential chains for blocks of ECM stage-one primes."""
import argparse
from collections import Counter
from functools import cache
from math import lcm, prod
from pathlib import Path
import json
import time

from flint import fmpz

DOUBLE = (0, 0, 255)
DEPTH = 36
DEVIATIONS = 3


def cost(ops):
    doubles = sum(d == 255 for _, _, d in ops)
    return 6 * len(ops) - doubles


def verify(ops):
    values = [1]
    for left, right, diff in ops:
        assert max(left, right) < min(31, len(values))
        a, b = values[-1-left], values[-1-right]
        if diff == 255:
            assert a == b
        else:
            assert diff < min(31, len(values)) and abs(a-b) == values[-1-diff]
        values.append(a+b)
    return values[-1]


def read_stock(path):
    stock = {}
    for line in path.read_text().splitlines():
        p, *fields = line.split()
        ops = tuple(tuple(map(int, f.split(','))) for f in fields)
        assert verify(ops) == int(p)
        stock[int(p)] = ops
    return stock


def enumerate_chains():
    best = {}
    path = [DOUBLE]

    def visit(a, b, ai, bi, di, deviations):
        i = len(path) + 1
        path.append((i-1-ai, i-1-bi, i-1-di))
        s = a+b
        if s not in best or len(path) < len(best[s]):
            best[s] = tuple(path)
        if len(path) <= DEPTH:
            visit(b, s, bi, i, ai, deviations)
            if deviations < DEVIATIONS:
                visit(a, s, ai, i, bi, deviations+1)
        path.pop()

    visit(1, 2, 0, 1, 0, 0)
    return best


@cache
def factor(s):
    return tuple((int(p), int(k)) for p, k in fmpz(s).factor())


def candidates(stock, best):
    weights = {p: cost(ops) for p, ops in stock.items()}
    options = []
    for s, ops in best.items():
        factors = factor(s)
        # Keep native handling of 2 and 3, including their order at the start.
        if factors[0][0] < 5 or factors[-1][0] not in weights or sum(k for _, k in factors) < 2:
            continue
        saving = sum(weights[p]*k for p,k in factors) - cost(ops)
        if saving > 0:
            assert verify(ops) == s
            options.append((s, factors, saving))
    return options


def inventory(stock, bound):
    inv = Counter()
    for p in stock:
        q = p
        while q <= bound:
            inv[p] += 1
            q *= p
    assert prod(p**k for p,k in inv.items()) == lcm(*range(1,bound+1))
    return inv


def pack(stock, best, options, bound):
    inv = inventory(stock, bound)
    flat = [p for p in sorted(inv) for _ in range(inv[p])]
    choices = []
    for density in (False, True):
        remaining = inv.copy()
        groups = []
        def priority(row):
            s, factors, gain = row
            n = sum(k for _, k in factors)
            return (-(gain/n if density else gain), -gain, s)
        for s, factors, gain in sorted((r for r in options if r[1][-1][0] <= bound),key=priority):
            while all(remaining[p]>=k for p,k in factors):
                groups.append(s)
                for p,k in factors:
                    remaining[p] -= k
        ordered = [p for p in sorted(remaining) for _ in range(remaining[p])]
        cut = inv[2]+inv[3]
        blocks = ordered[:cut] + groups + ordered[cut:]
        choices.append((sum(cost(stock[b] if b in stock else best[b]) for b in blocks), blocks, groups))
    _, packed, groups = min(choices, key=lambda c:c[0])
    assert prod(flat) == prod(packed)
    return flat, packed, groups


def generate(vendor, out, bounds):
    out.mkdir(parents=True,exist_ok=True)
    stock = read_stock(vendor)
    t = time.process_time()
    best = enumerate_chains()
    options = candidates(stock, best)
    search_s = time.process_time()-t
    summary = {"depth_additions":DEPTH,"max_deviations":DEVIATIONS,
               "distinct_endpoints":len(best),"positive_candidates":len(options),
               "catalogue_cpu_s":search_s,"bounds":{}}
    for bound in bounds:
        t = time.process_time()
        flat, packed, groups = pack(stock,best,options,bound)
        packing_time = time.process_time()-t
        rows = {}
        for name, blocks in (("flat",flat),("packed",packed)):
            ops = [op for b in blocks for op in (stock[b] if b in stock else best[b])]
            (out/f"{bound}-{name}.bin").write_bytes(bytes(v for op in ops for v in op))
            doubles = sum(op[-1]==255 for op in ops)
            rows[name] = {"adds":len(ops)-doubles,"doubles":doubles,"cost":cost(ops)}
        rows["group_count"] = len(groups)
        rows["example"] = max(groups,key=lambda s:sum(cost(stock[p])*k for p,k in factor(s))-cost(best[s]),default=None)
        rows["packing_cpu_s"] = packing_time
        summary["bounds"][bound] = rows
    (out/"counts.json").write_text(json.dumps(summary,indent=2)+"\n")
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vendor",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("bounds",type=int,nargs="+")
    args = parser.parse_args()
    print(json.dumps(generate(args.vendor,args.out,args.bounds),indent=2))
