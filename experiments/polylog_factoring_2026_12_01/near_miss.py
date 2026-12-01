"""Census one-sided CADO survivors and replay their exact relations through a verified split."""
import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json
from math import gcd, prod
import os
from pathlib import Path
import random
import re
import shutil
import subprocess
import sys
import tempfile

from flint import fmpz

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'polylog_factoring_2026_11_30'))
from bench_native_surplus import FIRST, WIDTH, instance, polynomial, trial

LIMIT = 6000
LPB = 15
BASE = 22
WIDE = 28
B = 1 << LPB
TRAIN = 'near-miss-discovery-v1'
TEST = 'near-miss-replication-v1'
HEADER = re.compile(r'# q = \((\d+), (\d+), (\d+)\)')


def las_options(poly, fb, lower, upper, mfb, extra=()):
    return ['-poly', poly, '-fb1', fb, '-lim0', LIMIT, '-lim1', LIMIT,
            '-lpb0', LPB, '-lpb1', LPB, '-mfb0', BASE, '-mfb1', mfb, *extra,
            '-I', 9, '-sqside', 1, '-q0', lower, '-q1', upper, '-t', 1]


def factors(number):
    pairs = fmpz(number).factor()
    assert all(p.is_prime() for p, _ in pairs)
    result = [int(p) for p, e in pairs for _ in range(e)]
    assert prod(result) == number
    return result


def relation(point, prime_lists):
    fields = [','.join(format(p, 'x') for p in primes) for primes in prime_lists]
    return f'{point[0]},{point[1]}:' + ':'.join(fields) + '\n'


def solve(lib, work, n, i, collector=None):
    work.mkdir()
    result, = trial(lib, work, n, i, multiples=((1, 1),), column_balancing=True,
                    collect_batch=collector)
    assert 1 < result['factor'] < n and n % result['factor'] == 0
    return result


def replay_pool(lib, work, stockdir, n, i, k, good, arm):
    seen = set()
    augmented = work/(arm+'-rows')
    augmented.mkdir()
    extra_per_batch = []
    for j in range(1,k+1):
        name = f'batch{j:03d}'
        ordinary = (stockdir/name).read_text()
        for line in ordinary.splitlines():
            if line and not line.startswith('#'):
                seen.add(tuple(map(int,line.split(':')[0].split(','))))
        rows = {p:line for p,line in good[j].items() if p not in seen}
        # Keep an ordinary row if the same coordinate turns up later. dup2 handles
        # this exactly as it would for real overlapping sieve intervals.
        (augmented/name).write_text(ordinary + ''.join(rows[p] for p in sorted(rows)))
        seen.update(rows)
        extra_per_batch.append(len(rows))

    def replay(call, poly, chunk, lower, upper):
        shutil.copyfile(augmented/chunk.name, chunk)

    result = solve(lib, work/arm, n, i, replay)
    assert result['batches'] <= k
    return result, extra_per_batch


def census(lib, work, bits, i, cohort, ranked=False):
    n = instance(bits, i, cohort)
    m, coeff, _ = polynomial(n)
    stockdir = work / 'stock'
    stock = solve(lib, stockdir, n, i)
    k = stock['batches']
    # Same native sieve regions and factor bases as stock. Only side 1's cap is relaxed.
    options = las_options(stockdir/'input.poly', stockdir/'fb', FIRST, FIRST + WIDTH*k, WIDE)
    command = [lib/'sieve/las', *options, '-batch-print-survivors', work/'surv', '-out', work/'wide.log']
    subprocess.run(list(map(str, command)), check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    files = sorted(work.glob('surv.*'))
    counts = Counter()
    bins = defaultdict(Counter)
    observations = []
    good = defaultdict(dict)
    candidates = defaultdict(dict)
    for file in files:
        for line in file.read_text().splitlines():
            if line.startswith('#'):
                q, root, side = map(int, HEADER.fullmatch(line).groups())
                assert side == 1 and FIRST <= q < FIRST + WIDTH*k
                continue
            a, b, rational_left, algebraic_left = map(int, line.split())
            counts['dump_records'] += 1
            if not (1 << BASE) < algebraic_left <= (1 << WIDE):
                continue
            if rational_left != 1 and not (rational_left < B and fmpz(rational_left).is_prime()):
                continue
            assert (a - root*b) % q == 0
            counts['in_band'] += 1
            batch = (q-FIRST)//WIDTH + 1
            if ranked:
                features = algebraic_left, rational_left
                old = candidates[batch].get((a,b), features)
                candidates[batch][a,b] = min(features,old)
            rational = abs(a-m*b)
            algebraic = abs(sum(c*a**j*b**(3-j) for j,c in enumerate(coeff)))
            assert rational % rational_left == 0 and algebraic % (q*algebraic_left) == 0
            left_factors = factors(algebraic_left)
            allowed = max(left_factors) < B
            # Independently verify both complete factorizations and primitivity before injection.
            complete = gcd(a,b) == 1 and allowed
            if complete:
                rf = factors(rational)
                af = factors(algebraic)
                complete = max(rf+af) < B
            key = f'{algebraic_left.bit_length()}b/' + ('smooth' if rational_left == 1 else 'oneprime')
            bins[key]['seen'] += 1
            bins[key]['accepted'] += int(complete)
            counts['accepted_records'] += int(complete)
            counts['residual_factors_below_limit'] += int(min(left_factors) < LIMIT)
            observations.append((q, root, a, b, rational_left, algebraic_left, left_factors, complete))
            if complete:
                good[batch][a,b] = relation((a,b), (rf, af))
    log = (work/'wide.log').read_text()
    reports = int(re.search(r'^# Total (\d+) reports', log, re.M)[1])
    assert reports == counts['dump_records']
    oracle, extra_per_batch = replay_pool(lib, work, stockdir, n, i, k, good, 'oracle')
    ranked_results = {}
    if ranked:
        for arm in ('smallest', 'smooth-partner'):
            chosen = defaultdict(dict)
            selected = []
            for j in range(1,k+1):
                pool = candidates[j]
                quota = (len(pool)+3)//4
                def score(point):
                    h,r = pool[point]
                    return (arm=='smooth-partner' and r!=1, h, point)
                points = sorted(pool,key=score)[:quota]
                selected.append(len(points))
                chosen[j] = {p:good[j][p] for p in points if p in good[j]}
            native, additions = replay_pool(lib, work, stockdir, n, i, k, chosen, arm)
            ranked_results[arm] = dict(selected=selected, additions=additions, native=native)
    digest = sha256()
    for obs in sorted(observations):
        digest.update((json.dumps(obs,separators=(',',':'))+'\n').encode())
    return dict(bits=bits, index=i, cohort=cohort, stock=stock, oracle=oracle,
                counts=dict(counts), bins={b:dict(d) for b,d in sorted(bins.items())},
                extra_per_batch=extra_per_batch, label_sha256=digest.hexdigest(), ranked=ranked_results)


def timed(lib, work, bits, i, cohort, arms):
    n = instance(bits,i,cohort)
    order = list(arms)
    random.Random(f'near-miss-order/{cohort}/{bits}/{i}').shuffle(order)
    for arm in order:
        def collect(call, poly, chunk, lower, upper):
            if arm == 'size':
                cutoff, extra = 27, ()
            elif arm == 'wide':
                cutoff, extra = WIDE, ()
            elif arm == 'fixed-screen':
                cutoff = WIDE
                unchanged = BASE/LPB + 0.3
                extra = ('-lambda0', unchanged, '-lambda1', unchanged)
            else:
                raise ValueError(arm)
            call('sieve/las', *las_options(poly, 'fb', lower, upper, cutoff, extra), '-out', chunk)
        result = solve(lib,work/arm,n,i,None if arm == 'stock' else collect)
        yield dict(bits=bits,index=i,cohort=cohort,arm=arm,**result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('lib', type=Path)
    parser.add_argument('mode', choices=['census','timed','ranked'])
    parser.add_argument('--bits', type=int, nargs='+', default=[100,110,118])
    parser.add_argument('--instances', type=int, default=1)
    parser.add_argument('--cohort', default=TRAIN)
    parser.add_argument('--arms', nargs='+', default=['stock','size','fixed-screen','wide'])
    args = parser.parse_args()
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    for i in range(args.instances):
        for bits in args.bits:
            with tempfile.TemporaryDirectory() as tmp:
                work = Path(tmp)
                if args.mode in ('census','ranked'):
                    data = census(args.lib.resolve(),work,bits,i,args.cohort,ranked=args.mode=='ranked')
                    print(json.dumps(data),flush=True)
                else:
                    for row in timed(args.lib.resolve(),work,bits,i,args.cohort,args.arms):
                        print(json.dumps(row),flush=True)


if __name__ == '__main__':
    main()
