"""Exhaust small multipliers for input-dependent positive binary norms."""
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import count
import json
from math import gcd, isqrt
from pathlib import Path
import sys

from gmpy2 import iroot
from sympy.ntheory.residue_ntheory import sqrt_mod

from bench_cubic_root_choice import input_number

SIZES = (20, 28, 36, 44)
CUTOFFS = (1, 4, 16, 32)
FIXED = (257, 263, 269, 271)


def seeds(n):
    s = isqrt(n)
    yield 'near', [s - j for j in range(8)]
    yield 'mckee', [isqrt(n - int(iroot(n * n, 3)[0]))]
    deep = []
    for j in range(8):
        digest = sha256(f'adaptive-euler/{n}/{j}'.encode()).digest()
        deep.append(1 + int.from_bytes(digest, 'big') % (s // 2))
    yield 'deep', list(dict.fromkeys(deep))


@lru_cache(maxsize=4096)
def roots(value, modulus):
    return sqrt_mod(value, modulus, all_roots=True)


def positive_x(n, d, k, limit):
    bound = isqrt(k * n - d)
    for residue in roots((k * n) % d, d):
        first = int(residue) or d
        last = bound if limit is None else min(bound, first + (limit - 1) * d)
        yield from range(first, last + 1, d)


def scan(n, d, a=None):
    row = dict(d=d, a=a, seed_factor=None, root_queries=0, square_tests=0,
               coordinate_factors=[], points=[], first_k=None)
    if a is not None and gcd(a, n) > 1:
        row['seed_factor'] = gcd(a, n)
        return row

    classes = set() if a is None else {min(a, n-a)}
    for k in range(1, max(CUTOFFS) + 1):
        row['root_queries'] += 1
        for x in positive_x(n, d, k, 64 if a is None else None):
            row['square_tests'] += 1
            y2 = (k * n - x * x) // d
            y = isqrt(y2)
            if y * y != y2:
                continue
            direct = sorted({g for c in (x, y) if 1 < (g := gcd(c, n)) < n})
            if direct:
                row['coordinate_factors'].append([k, x, y, direct])
            if gcd(x, y) != 1 or gcd(x * y, n) != 1:
                continue
            r = x * pow(y, -1, n) % n
            r = min(r, n-r)
            row['points'].append([k, x, y, r])
            if classes and r not in classes and row['first_k'] is None:
                other = next(iter(classes))
                f = gcd(r - other, n)
                assert 1 < f < n
                row.update(first_k=k, factor=f)
            classes.add(r)
    return row


def cohort():
    for bits in SIZES:
        used = set()
        for index in count():
            try:
                n = input_number(bits, index, 'adaptive-euler-v1')
            except AssertionError:
                continue
            if n in used:
                continue
            used.add(n)
            yield bits, index, n
            if len(used) == 12:
                break


def run():
    for bits, index, n in cohort():
        arms = {arm: [scan(n, n - a*a, a) for a in aa] for arm, aa in seeds(n)}
        arms['fixed'] = [scan(n, d) for d in FIXED]
        print(json.dumps(dict(bits=bits, index=index, n=n, arms=arms)), flush=True)


def summarize(path):
    groups = defaultdict(list)
    for line in Path(path).read_text().splitlines():
        row = json.loads(line)
        for arm, labels in row['arms'].items():
            groups[row['bits'], arm].append(labels)
    for (bits, arm), runs in groups.items():
        all_labels = [label for labels in runs for label in labels]
        print(bits, arm, 'splits', [sum(any(
            label['first_k'] is not None and label['first_k'] <= k for label in labels
        ) for labels in runs) for k in CUTOFFS],
              'gcd_inputs', sum(any(label['seed_factor'] for label in labels) for labels in runs),
              'coordinate_inputs', sum(any(label['coordinate_factors'] for label in labels) for labels in runs),
              'queries', sum(label['root_queries'] for label in all_labels),
              'tests', sum(label['square_tests'] for label in all_labels))


if __name__ == '__main__':
    if len(sys.argv) == 2:
        summarize(sys.argv[1])
    else:
        run()
