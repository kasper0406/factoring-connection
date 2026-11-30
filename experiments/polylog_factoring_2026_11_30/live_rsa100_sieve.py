"""Expose prefix-only sieve statistics and test a prospective choice on two fresh blocks."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

from flint import fmpz_mod_poly_ctx
from gmpy2 import next_prime

from sample_rsa100_nfs import child_cpu, rel_counts

BANDS = {2: 850000, 12: 950000, 32: 1050000}
WIDTH = 100000
BUDGET = 32
LIMITS = (650000, 800000)


def parse(line):
    pt, rat, alg = line.split(':')
    a, b = map(int, pt.split(','))
    columns = set()
    for side, field in enumerate((rat, alg)):
        for text in field.split(','):
            if not text:
                continue
            p = int(text, 16)
            if p > LIMITS[side]:
                root = (a*pow(b, -1, p) % p if b % p else -1) if side else 0
                columns.symmetric_difference_update(((side, p, root),))
    return (a, b), columns


def add(pivots, columns):
    while columns:
        key = max(columns)
        if key not in pivots:
            pivots[key] = frozenset(columns)
            return
        columns = columns ^ pivots[key]


def state(work, checkpoint):
    matches = re.findall(r"Found (\d+) relations in '([^']+)', total is now (\d+)/(\d+)",
                         (work/'c100.log').read_text())
    if len(matches) < checkpoint:
        raise SystemExit(f'{len(matches)} completed units; waiting for {checkpoint}')
    done = matches[:checkpoint]
    pts = set()
    freq, pivots = Counter(), {}
    sampled, recent_cpu, recent_yield = 0, 0.0, 0
    files = []
    for expected, filename, _, _ in done[-2:]:
        path = work/'c100.upload'/Path(filename).name
        files.append(path.name)
        pos, cpu = 0, None
        with gzip.open(path, 'rt') as inp:
            for line in inp:
                if line.startswith('# Total cpu time '):
                    cpu = float(line.split()[4].removesuffix('s'))
                if line.startswith('#') or not line.strip():
                    continue
                pos += 1
                if pos % 3 or pos > 24000:
                    continue
                sampled += 1
                xy, cols = parse(line.strip())
                if xy in pts:
                    continue
                pts.add(xy)
                freq.update(cols)
                add(pivots, cols)
        assert pos == int(expected) and cpu is not None
        recent_cpu += cpu
        recent_yield += pos
    lo = BANDS[checkpoint]
    targets = sorted((p, r) for (s, p, r), c in freq.items()
                     if s == 1 and c == 1 and lo <= p < lo+WIDTH and r >= 0)
    assert len(targets) >= BUDGET
    info = dict(checkpoint=checkpoint, files=files, total=int(done[-1][2]), target=int(done[-1][3]),
                latest_two_raw=recent_yield, latest_two_cpu=recent_cpu, sample_rows=sampled,
                unique=len(pts), singleton_columns=sum(v==1 for v in freq.values()), large_columns=len(freq),
                sample_surplus=len(pts)-len(pivots), eligible_target_ideals=len(targets),
                filter_status='not reported in this collection prefix')
    return info, pts, freq, pivots, targets[:BUDGET]


def schedules(poly, checkpoint, targets):
    start = BANDS[checkpoint]
    ordinary = []
    p = start-1
    algebraic = list(poly.get_polynomial(1))
    while len(ordinary) < BUDGET:
        p = int(next_prime(p))
        assert p < start+WIDTH
        if algebraic[-1] % p:
            roots = fmpz_mod_poly_ctx(p)(algebraic).roots()
            ordinary.extend((p, int(r)) for r in sorted(int(r) for r, _ in roots))
    return {'ordinary': ordinary[:BUDGET], 'singletons': targets}


def run(mode, root, work, checkpoint):
    sys.path.insert(0, str(root/'scripts'))
    from cadofactor.cadotask import Polynomials
    path = work/'c100.poly'
    poly = Polynomials(path.read_text().splitlines())
    info, pts, freq, pivots, targets = state(work, checkpoint)
    actions = schedules(poly, checkpoint, targets)
    for arm, ideals in actions.items():
        assert all(poly.get_polynomial(1).eval_h(r, 1) % p == 0 for p, r in ideals)
        info[arm] = dict(q_min=ideals[0][0], q_max=ideals[-1][0],
                         previous_singletons=sum(freq[1, p, r] == 1 for p, r in ideals))
    if mode == 'observe':
        return info
    results = {}
    with TemporaryDirectory() as tmp:
        todo, output = Path(tmp)/'todo', Path(tmp)/'rels'
        for arm, ideals in actions.items():
            todo.write_text(''.join(f'1 {p} {r}\n' for p, r in ideals))
            cmd = [root/'sieve/las', '-poly', path, '-fb1', work/'c100.roots1.gz',
                   '-todo', todo, '-I', 11, '-lim0', LIMITS[0], '-lim1', LIMITS[1],
                   '-lpb0', 25, '-lpb1', 26, '-lambda0', 1.90, '-lambda1', 1.93,
                   '-mfb0', 48, '-mfb1', 51, '-ncurves0', 9, '-ncurves1', 11,
                   '-t', 1, '-out', output]
            t = child_cpu()
            subprocess.run(list(map(str, cmd)), capture_output=True, text=True, check=True)
            cpu = child_cpu()-t
            text = output.read_text()
            raw, unique = rel_counts(text, [poly.get_polynomial(s) for s in (0, 1)])
            assert re.search(rf'for {BUDGET} special-q', text)
            basis = dict(pivots)
            seen = set(pts)
            for line in text.splitlines():
                if not line or line.startswith('#'):
                    continue
                xy, cols = parse(line)
                if xy not in seen:
                    add(basis, cols)
                    seen.add(xy)
            fresh = len(seen)-len(pts)
            surplus = fresh-(len(basis)-len(pivots))
            results[arm] = dict(raw=raw, unique_block=unique, new_rows=fresh,
                                marginal_surplus=surplus, native_cpu=cpu)
    return dict(checkpoint=checkpoint, results=results)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('mode', choices=('observe', 'replay'))
    cli.add_argument('cado_lib', type=Path)
    cli.add_argument('work', type=Path)
    cli.add_argument('checkpoint', type=int, choices=BANDS)
    args = cli.parse_args()
    print(json.dumps(run(args.mode, args.cado_lib.resolve(), args.work.resolve(), args.checkpoint)))
