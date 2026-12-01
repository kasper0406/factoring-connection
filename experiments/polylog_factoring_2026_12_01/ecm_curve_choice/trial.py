"""Public-input ECM family trial. The phase controls disjoint prime populations."""
import argparse
import csv
import ctypes
from hashlib import blake2s
from math import gcd
import os
from pathlib import Path
from random import Random
from time import process_time_ns

import gmpy2
from curves import catalogue, NAMES, COUNT

BOUNDS = {44:45, 56:100, 68:220}
SIZES = tuple(BOUNDS)
CASES = {"train":1600, "validation":800, "test":3000}
POOLS = {"train":range(0,4),"validation":range(4,6),"test":range(6,10)}


def draw_prime(rng,bits,phase,used):
    while True:
        p = (3<<(bits-2)) | rng.getrandbits(bits-2) | 1
        if p in used or not gmpy2.is_prime(p):
            continue
        bucket = blake2s(str(p).encode(),person=b"ecm-part",digest_size=4).digest()
        if int.from_bytes(bucket,"little")%10 in POOLS[phase]:
            used.add(p)
            return p


def inputs(phase, count=None, domain="public-ecm-choice-v1"):
    cases = []
    for size in SIZES:
        rng = Random(domain+"/"+phase+"/"+str(size))
        used = set()
        for _ in range(count or CASES[phase]):
            p = draw_prime(rng,size//2,phase,used)
            q = draw_prime(rng,size//2,phase,used)
            assert (p*q).bit_length()==size
            cases.append((p*q,p,q))
    Random("interleave-ecm-"+phase).shuffle(cases)
    return cases


def index(n):
    raw = n.to_bytes((n.bit_length()+7)//8,"little")
    return int.from_bytes(blake2s(raw,digest_size=4,person=b"ecm-curv").digest(),"little")%COUNT


def symbol(c,n):
    return int(gmpy2.jacobi(c.character,n))


class Engine:
    def __init__(self,so,curves=None):
        self.catalogue = curves if curves is not None else catalogue()
        run = ctypes.CDLL(str(so.resolve())).run_curve
        run.argtypes = [ctypes.c_char_p,ctypes.c_char_p,ctypes.c_char_p,ctypes.c_ulong,
                        ctypes.POINTER(ctypes.c_char)]
        run.restype = ctypes.c_int
        self.run = run

    def evaluate(self,n,arm,i):
        c = self.catalogue[arm][i]
        divisor = gcd(c.den,n)
        if divisor!=1:
            return divisor,0
        inv = pow(c.den,-1,n)
        a,x = c.a_num*inv%n,c.x_num*inv%n
        divisor = gcd((a*a-4)*x*(x*x+a*x+1),n)
        if divisor!=1:
            return divisor,0
        buf = ctypes.create_string_buffer(80)
        status = self.run(str(n).encode(),str(a).encode(),str(x).encode(),BOUNDS[n.bit_length()],buf)
        if status<0:
            raise ValueError(f"GMP-ECM returned {status} for input {n}, family {arm}, curve {i}")
        divisor = int(buf.value)
        assert divisor>=1 and n%divisor==0
        return divisor,status


def record(engine, phase, out, domain="public-ecm-choice-v1"):
    order = Random("public-ecm-arms-"+phase)
    with out.open("w") as fp:
        writer = csv.writer(fp,lineterminator="\n")
        writer.writerow(["n","p","q","arm","curve","jacobi","factor","stage","cpu_ns"])
        for n,p,q in inputs(phase,domain=domain):
            arms = list(range(len(NAMES)))
            order.shuffle(arms)
            for arm in arms:
                t = process_time_ns()
                i = index(n)
                factor,status = engine.evaluate(n,arm,i)
                ns = process_time_ns()-t
                assert factor in (1,p,q,n)
                writer.writerow([n,p,q,arm,i,symbol(engine.catalogue[arm][i],n),factor,status,ns])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library",type=Path)
    parser.add_argument("phase",choices=CASES)
    parser.add_argument("out",type=Path)
    args = parser.parse_args()
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    record(Engine(args.library),args.phase,args.out)
