"""Compare CADO's highest-ranked polynomial pairs on disjoint special-q samples."""

import argparse
from hashlib import sha256
import json
from math import prod
from pathlib import Path
import re
import resource
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic

RANGES = {'pilot': (24, (190000, 220000)), 'eval': (64, (265000, 345000, 450000))}


def child_cpu():
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return usage.ru_utime + usage.ru_stime


def rel_counts(output, polys):
    seen = set()
    raw = 0
    for line in output.splitlines():
        if not line or line.startswith('#'):
            continue
        pt, rat, alg = line.split(':')
        a, b = map(int, pt.split(','))
        for field, poly in zip((rat, alg), polys):
            factors = [int(p, 16) for p in field.split(',') if p]
            assert abs(poly.eval_h(a, b)) == prod(factors)
        raw += 1
        seen.add((a, b))
    return raw, len(seen)


def sample(root, directory, phase, fb_bits):
    sys.path.insert(0, str(root/'scripts'))
    from cadofactor.cadotask import Polynomials

    choices = []
    for path in directory.glob('c100.poly.*'):
        if path.suffix[1:].isdigit():
            poly = Polynomials(path.read_text().splitlines())
            assert poly.MurphyF > 0
            choices.append((poly.MurphyF, path.name, poly))
    choices = sorted(choices, key=lambda r: (-r[0], r[1]))[:3]
    assert choices
    count, starts = RANGES[phase]
    # Rotate execution order by range. Each native LAS process has one thread.
    with TemporaryDirectory() as tmp:
        for _, filename, _ in choices:
            subprocess.run([root/'sieve/makefb', '-poly', directory/filename,
                            '-lim', '800000', '-maxbits', str(fb_bits), '-t', '1',
                            '-out', Path(tmp)/(filename+'.fb')], capture_output=True, check=True)
        for i, start in enumerate(starts):
            for score, filename, poly in choices[i % len(choices):]+choices[:i % len(choices)]:
                path = directory/filename
                output = Path(tmp)/'relations'
                cmd = [root/'sieve/las', '-poly', path, '-fb1', Path(tmp)/(filename+'.fb'), '-sqside', 1, '-q0', start, '-nq', count,
                       '-I', 11, '-lim0', 650000, '-lim1', 800000, '-lpb0', 25, '-lpb1', 26,
                       '-lambda0', 1.90, '-lambda1', 1.93, '-mfb0', 48, '-mfb1', 51,
                       '-ncurves0', 9, '-ncurves1', 11, '-t', 1, '-out', output]
                tick, cpu = monotonic(), child_cpu()
                result = subprocess.run(list(map(str, cmd)), capture_output=True, text=True)
                if result.returncode:
                    raise RuntimeError(result.stderr[-2000:])
                wall, cpu = monotonic()-tick, child_cpu()-cpu
                data = output.read_text()
                raw, unique = rel_counts(data, [poly.get_polynomial(s) for s in (0, 1)])
                # The 'total of ... reports' footer includes the observed number of q ideals.
                assert re.search(rf'for {count} special-q', data), data[-2000:]
                yield dict(phase=phase, file=filename, sha256=sha256(path.read_bytes()).hexdigest(),
                           refined=score, start=start, q_count=count, fb_power_bits=fb_bits, reports=raw, unique=unique,
                           cpu=cpu, wall=wall)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('phase', choices=RANGES)
    parser.add_argument('cado_lib', type=Path)
    parser.add_argument('polynomials', type=Path)
    parser.add_argument('--fb-bits', type=int, choices=(11, 21), default=21)
    args = parser.parse_args()
    for row in sample(args.cado_lib.resolve(), args.polynomials.resolve(), args.phase, args.fb_bits):
        print(json.dumps(row), flush=True)
