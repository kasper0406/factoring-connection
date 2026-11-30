"""Single-core, alternating-order follow-up to the RSA-100 primary SIQS timing."""

import argparse
import json
import os
from pathlib import Path

from bench_rsa_formula_ladder import cases, number, run, TAG


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    args = parser.parse_args()
    cpu = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {cpu})
    for bits, name, n in cases():
        if bits != 330:
            continue
        for rep in range(6 if name == 'rsa100' else 2):
            seed = number(f'{TAG}/cpu-crossover/{name}/{rep}')
            for scale in ((100, 125) if rep % 2 == 0 else (125, 100)):
                row = dict(phase='cpu-crossover', bits=bits, case=name, n=n, rep=rep,
                           seed=seed, scale=scale, limit=4096, pinned_cpu=cpu)
                print(json.dumps(run((str(args.binary.resolve()), row))), flush=True)
