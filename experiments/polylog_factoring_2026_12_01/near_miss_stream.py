"""Keep one native LAS worker alive between the small benchmark's filter checkpoints."""
import argparse
from contextlib import contextmanager
import json
import os
from pathlib import Path
import random
import re
import signal
import subprocess
import tempfile
from time import perf_counter

from near_miss import BASE, FIRST, LPB, TEST, WIDE, instance, las_options, solve

HEADER = re.compile(rb'# Now sieving side-1 q=(\d+); rho=(\d+)')


@contextmanager
def streaming(lib, arm):
    worker = None
    pending = None
    diagnostic = None

    def collect(call, poly, chunk, lower, upper):
        nonlocal worker, pending, diagnostic
        if worker is None:
            cap = {'stock': BASE, 'size': 27, 'fixed-screen': WIDE, 'wide': WIDE}[arm]
            unchanged = BASE/LPB + 0.3
            extra = ('-lambda0',unchanged,'-lambda1',unchanged) if arm == 'fixed-screen' else ()
            options = las_options(poly,'fb',FIRST,1<<LPB,cap,extra)
            # -sync drains cofactoring for this special-q before emitting the next header.
            cmd = ['stdbuf','-oL',lib/'sieve/las',*options,'-sync']
            diagnostic = (poly.parent/'stream.stderr').open('wb')
            worker = subprocess.Popen(list(map(str,cmd)),stdout=subprocess.PIPE,stderr=diagnostic,cwd=poly.parent)
        else:
            worker.send_signal(signal.SIGCONT)
        with chunk.open('wb') as dest:
            while True:
                line = pending or worker.stdout.readline()
                pending = None
                if not line:
                    code = worker.wait()
                    if code or upper != (1 << LPB):
                        raise RuntimeError(f'Unexpected LAS termination ({code}) before q={upper}')
                    return
                if line.startswith(b'#'):
                    header = HEADER.match(line)
                    if header:
                        q, root = map(int,header.groups())
                        assert q >= lower
                        if q >= upper:
                            pending = line
                            worker.send_signal(signal.SIGSTOP)
                            return
                elif line.strip():
                    a,b = map(int,line.split(b':',1)[0].split(b','))
                    assert (a-b*root) % q == 0
                    dest.write(line)

    try:
        yield collect
    finally:
        if worker is not None:
            worker.kill()
            worker.wait()
            worker.stdout.close()
        if diagnostic:
            diagnostic.close()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('lib',type=Path)
    parser.add_argument('--cohort',default=TEST)
    parser.add_argument('--instances',type=int,default=3)
    parser.add_argument('--bits',type=int,nargs='+',default=[100,110,118])
    args = parser.parse_args()
    lib = args.lib.resolve()
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    for i in range(args.instances):
        for bits in args.bits:
            n = instance(bits,i,args.cohort)
            arms = ['stock','size','wide','fixed-screen']
            random.Random(f'stream/{bits}/{i}').shuffle(arms)
            for arm in arms:
                with tempfile.TemporaryDirectory() as tmp:
                    start = perf_counter()
                    with streaming(lib,arm) as collect:
                        result = solve(lib,Path(tmp)/arm,n,i,collect)
                    elapsed = perf_counter()-start
                print(json.dumps(dict(bits=bits,index=i,cohort=args.cohort,arm=arm,
                                      observed_elapsed_s=elapsed,**result)),flush=True)
