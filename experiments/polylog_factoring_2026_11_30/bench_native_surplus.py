"""Compare nested special-q ranges through a verified factor using native CADO stages."""

import argparse
import json
import os
from pathlib import Path
import random
import re
import subprocess
import tempfile
from time import perf_counter

from bench_sieve_stopping import instance, polynomial


WIDTH = 250
FIRST = 6000
MULTIPLIERS = ((1, 1), (5, 4), (3, 2), (2, 1))


def trial(root, work, n, order_seed, *, multiples=MULTIPLIERS, order=None,
          exhaust=False, observe=None, build_polynomial=polynomial, select_roots=None,
          rescale_roots=False, column_balancing=False, collect_batch=None):
    # Combine the final partial interval with its predecessor.
    last_interval = ((1 << 15) - FIRST) // WIDTH
    if order is None:
        order = list(range(1, last_interval + 1))
    poly = work / 'input.poly'
    log = work / 'last.log'

    def call(binary, *arguments, check=True, cwd=work):
        command = [root / binary, *map(str, arguments)]
        with log.open('w') as output:
            result = subprocess.run(command, stdout=output, stderr=subprocess.STDOUT, cwd=cwd)
        msg = log.read_text()
        if result.returncode and check:
            raise RuntimeError(f'{binary} exited {result.returncode}\n{msg[-1600:]}')
        return result.returncode, msg

    start = perf_counter()
    m, coefficients, skew = build_polynomial(n)
    poly.write_text(f'n: {n}\nskew: {skew}\nY0: {-m}\nY1: 1\n'
                    + ''.join(f'c{i}: {c}\n' for i, c in enumerate(coefficients)))
    call('sieve/makefb', '-poly', poly, '-lim', 6000, '-maxbits', 15, '-out', 'fb', '-t', 1)
    call('sieve/freerel', '-poly', poly, '-lpb0', 15, '-lpb1', 15, '-renumber', 'renumber',
         '-out', 'free', '-t', 1)
    setup = perf_counter() - start
    chunks = []
    raw = []
    collection = []
    failed_probes = 0
    first = None

    def filter_prefix(k, directory):
        # The already collected earlier chunks are read again in each policy.
        nonempty = [chunk for i, chunk in enumerate(chunks[:k])
                    if raw[i] > (raw[i-1] if i else 0)]
        if not nonempty:
            return False
        ren = directory / 'unique'
        ren.mkdir(parents=True)
        call('filter/dup2', '-poly', poly, '-renumber', work / 'renumber', '-nrels', raw[k-1],
             '-outdir', ren, *nonempty, cwd=directory)
        files = [ren / chunk.name for chunk in nonempty]
        code, info = call('filter/purge', '-out', 'purged', '-t', 1, *files, work / 'free',
                          check=False, cwd=directory)
        if code:
            if 'number of rows < number of columns + keep' not in info and 'excess <' not in info:
                raise RuntimeError(info[-1500:])
            return False
        return True

    def finish(k, directory, filter_cost):
        fractions = [f'{a}/{b}' for a, b in multiples if (a*first+b-1)//b == k]
        if exhaust and k == len(order):
            fractions.append('full')
        start = perf_counter()
        call('filter/merge', '-mat', 'purged', '-out', 'history', '-t', 1, cwd=directory)
        _, out = call('filter/replay', '-purged', 'purged', '-his', 'history', '-index', 'ind',
                      '-out', 'matrix.bin', cwd=directory)
        rows, cols = map(int, re.search(r'Sparse submatrix: nrows=(\d+) ncols=(\d+)', out).groups())
        weight = int(re.search(r'Weight of the sparse submatrix: (\d+)', out)[1])
        filter_cost += perf_counter() - start
        start = perf_counter()
        # The CADO 3.0.0 dispatcher implements column permutations for this layout.
        balance_args = ('balancing_options=reorder=columns',) if column_balancing else ()
        call('linalg/bwc/bwc.pl', ':complete', f'matrix={directory}/matrix.bin',
             f'wdir={directory}/bwc', 'mn=64', 'thr=1x1', 'mpi=1x1', 'nullspace=left',
             'seed=42', *balance_args, cwd=directory)
        bw_time = perf_counter() - start
        start = perf_counter()
        _, out = call('linalg/characters', '-poly', poly, '-purged', 'purged', '-index', 'ind',
                      '-lpb0', 15, '-lpb1', 15, '-nchar', 40, '-ker', 'bwc/W', '-heavyblock',
                      'matrix.dense.bin', '-out', 'kernel', '-t', 1, cwd=directory)
        count = int(re.search(r'Wrote (\d+) non-zero dependencies', out)[1])
        call('sqrt/sqrt', '-poly', poly, '-purged', 'purged', '-index', 'ind', '-ker', 'kernel',
             '-prefix', 'sq', '-ab', '-t', 1, cwd=directory)
        factor = None
        attempts = 0
        order_roots = (range(count) if select_roots is None else
                       select_roots(chunks[:k], directory, count, n, m, coefficients))
        root_poly, root_prefix = poly, 'sq'
        if rescale_roots:
            # In the isomorphic basis z=4*theta the polynomial is reducible mod 2.
            # This makes the native square-root stage choose an odd lifting prime.
            root_poly, root_prefix = directory/'root.poly', 'scaled'
            root_poly.write_text(f'n: {n}\nskew: {skew}\nY0: {-4*m}\nY1: 1\n' +
                                 ''.join(f'c{i}: {c*4**(3-i)}\n' for i,c in enumerate(coefficients)))
        for j in order_roots:
            attempts += 1
            if rescale_roots:
                with (directory/f'sq.{j:03d}').open() as src, (directory/f'scaled.{j:03d}').open('w') as dst:
                    for line in src:
                        a,b = map(int,line.split())
                        print(4*a if b else a,b,file=dst)
            _, out = call('sqrt/sqrt', '-poly', root_poly, '-prefix', root_prefix, '-dep', j, '-side0',
                          '-side1', '-gcd', '-t', 1, cwd=directory)
            for line in out.splitlines():
                if re.fullmatch(r'[0-9]+', line):
                    d = int(line)
                    if 1 < d < n and n % d == 0:
                        factor = d
                        break
            if factor is not None:
                break
        final_time = perf_counter() - start
        total = setup + collection[k-1] + failed_probes + filter_cost + bw_time + final_time
        result = dict(n=n, multipliers=fractions, first_batches=first, batches=k, raw=raw[k-1],
                    matrix_rows=rows, matrix_cols=cols, sparse_nonzeros=weight, setup_s=setup,
                    sieve_s=collection[k-1], failed_probes_s=failed_probes, filter_s=filter_cost,
                    block_wiedemann_s=bw_time, characters_sqrt_s=final_time, total_s=total,
                    dependencies=count, sqrt_attempts=attempts, factor=factor)

        if observe is not None:
            observe(result, directory, chunks[:k], raw[:k], collection[:k])
        return result

    for k, physical in enumerate(order, 1):
        start = perf_counter()
        chunk = work / f'batch{physical:03d}'
        upper = (1 << 15) if physical == last_interval else FIRST + WIDTH*physical
        lower = FIRST + WIDTH*(physical-1)
        if collect_batch is None:
            call('sieve/las', '-poly', poly, '-fb1', 'fb', '-lim0', 6000, '-lim1', 6000,
                 '-lpb0', 15, '-lpb1', 15, '-mfb0', 22, '-mfb1', 22, '-I', 9, '-sqside', 1,
                 '-q0', lower, '-q1', upper, '-t', 1, '-out', chunk)
        else:
            collect_batch(call, poly, chunk, lower, upper)
        chunks.append(chunk)
        count = sum(bool(line.strip()) and not line.startswith('#') for line in chunk.read_text().splitlines())
        raw.append(count + (raw[-1] if raw else 0))
        collection.append(perf_counter() - start + (collection[-1] if collection else 0))
        if first is None:
            start = perf_counter()
            directory = work / f'prefix{k:03d}'
            accepted = filter_prefix(k, directory)
            cost = perf_counter() - start
            if accepted:
                first = k
                first_cost = cost
            else:
                failed_probes += cost
        if first is not None and not exhaust and all(k*b >= a*first for a, b in multiples):
            break
    if first is None or (not exhaust and any(k*b < a*first for a, b in multiples)):
        raise RuntimeError('Configured collection budget did not cover the planned prefixes.')

    sizes = {(a*first+b-1)//b for a, b in multiples if (a*first+b-1)//b <= k}
    if exhaust:
        sizes.add(len(order))
    sizes = sorted(sizes)
    random.Random(order_seed).shuffle(sizes)
    for k in sizes:
        directory = work / f'prefix{k:03d}'
        if k == first:
            cost = first_cost
        else:
            start = perf_counter()
            if not filter_prefix(k, directory):
                raise RuntimeError('Larger prefix failed purge.')
            cost = perf_counter() - start
        yield finish(k, directory, cost)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cado_lib', type=Path)
    parser.add_argument('--cohort', default='native-surplus-holdout')
    parser.add_argument('--bits', type=int, default=110)
    parser.add_argument('--instances', type=int, default=6)
    args = parser.parse_args()
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    for i in range(args.instances):
        n = instance(args.bits, i, args.cohort)
        with tempfile.TemporaryDirectory() as tmp:
            for result in trial(args.cado_lib.resolve(), Path(tmp), n, i):
                print(json.dumps(dict(index=i, bits=args.bits, **result)), flush=True)
