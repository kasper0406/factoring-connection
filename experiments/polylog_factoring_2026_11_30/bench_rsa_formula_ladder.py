"""Blinded native SIQS formula-scale pilot and held-out replays on a bit ladder."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import resource
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

from gmpy2 import is_prime

from bench_sieve_stopping import instance

TAG = 'rsa-formula-ladder-v1'
RSA100 = int('15226050279225333605356183781326374297180681149613'
             '80688657908494580122963258952897654000350692006139')
PILOT = {112: 8, 144: 16, 176: 32, 208: 64, 240: 128, 280: 256, 330: 512}
SCALES = (100, 80, 125)


def number(text):
    return int.from_bytes(sha256(text.encode()).digest()[:4], 'big') or 1


def cases():
    for bits in PILOT:
        for i in range(4 if bits <= 208 else 2):
            yield bits, f'{bits}-{i}', instance(bits, i, TAG)
    yield 330, 'rsa100', RSA100


def tasks(phase):
    for bits, name, n in cases():
        for rep in range(3 if phase == 'eval' and name == 'rsa100' else 1):
            seed = number(f'{TAG}/{name}/{phase}/{rep}')
            mask = f'{number(TAG+"/blind/"+name):08x}'
            limit = PILOT[bits] if phase == 'pilot' else (0 if bits <= 208 else 4096)
            # Shuffle arm execution order reproducibly, outside chooser control.
            for scale in sorted(SCALES, key=lambda s: number(f'{seed}/{s}')):
                yield dict(phase=phase, case=name, mask=mask, n=n, bits=bits,
                           rep=rep, seed=seed, scale=scale, limit=limit)


def usable_graph(savefile):
    # Recover full and partial relation counts and cycle rank from saved edges.
    parent = {}
    def root(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    full = partial = cycles = 0
    with savefile.open() as f:
        for line in f:
            if not line.startswith('R '):
                continue
            u, v = (int(p, 16) for p in line.rsplit(' L ', 1)[1].split())
            if u == v:
                full += 1
            else:
                partial += 1
                x, y = root(u), root(v)
                if x == y:
                    cycles += 1
                else:
                    parent[x] = y
    return full, partial, full+cycles


def child_cpu():
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return usage.ru_utime + usage.ru_stime


def run(job):
    binary, row = job
    env = dict(os.environ, QS_STUDY_SEED=str(row['seed']), QS_STUDY_SCALE=str(row['scale']),
               QS_STUDY_LIMIT=str(row['limit']))
    with TemporaryDirectory() as folder:
        start = monotonic()
        cpu = child_cpu()
        result = subprocess.run([binary, '-v', str(row['n'])], cwd=folder, env=env,
                                capture_output=True, text=True, check=True, timeout=180)
        cpu = child_cpu()-cpu
        wall = monotonic()-start
        output = result.stdout
        fields = re.findall(r'^STUDY_RESULT (\d+) (\d+) (\d+) (\d+)$', output, re.M)
        target = int(re.search(r'^STUDY_TARGET (\d+)$', output, re.M)[1])
        assert len(fields) == 1, output[-2400:]
        polys, full, partial, usable = map(int, fields[0])
        factors = [int(x) for x in re.findall(r'^(?:prp|p)\d+ factor: (\d+)$', output, re.M)]
        if row['limit']:
            assert not factors and polys == row['limit']
            assert usable_graph(Path(folder)/'msieve.dat') == (full, partial, usable)
        else:
            assert len(factors) == 2 and factors[0]*factors[1] == row['n'] and all(map(is_prime, factors))
        return dict(**row, polys=polys, target=target, full=full, partial=partial,
                    usable=usable, factors=factors, cpu=cpu, wall=wall)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('phase', choices=('pilot','eval'))
    parser.add_argument('binary', type=Path)
    parser.add_argument('--workers', type=int, default=3)
    args = parser.parse_args()
    binary = str(args.binary.resolve())
    with ProcessPoolExecutor(args.workers) as pool:
        for row in pool.map(run, ((binary, row) for row in tasks(args.phase))):
            print(json.dumps(row), flush=True)
