"""Time complete small cubic NFS prototype runs, varying collection and stopping rules."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from math import gcd, isqrt, prod
import os
from pathlib import Path
import random
import subprocess
import tempfile
from time import perf_counter

from flint import fmpz_mod_poly_ctx, fmpz_poly
from gmpy2 import iroot, next_prime

LIMIT = 3000
LARGE_BITS = 14
FIRST_Q = 3000
BATCH = 16
LOOKAHEAD = 128
MAX_BATCHES = 160
LEADING = 1000


def instance(bits, index, cohort):
    # Instance construction is outside the clock. Each timed trial receives N only.
    half = bits//2
    def prime(side):
        key = f'nfs-stopping-v1/{cohort}/{bits}/{index}/{side}'.encode()
        low = int.from_bytes(sha256(key).digest(), 'big') % (1 << (half-2))
        return int(next_prime(3*(1 << (half-2))+low))
    p, q = prime(0), prime(1)
    assert p != q and (p*q).bit_length() == bits
    return p*q


def polynomial(n):
    m = int(iroot(n//LEADING, 3)[0])
    residual = n-LEADING*m**3
    coeff = []
    for _ in range(2):
        digit = (residual+m//2) % m-m//2
        coeff.append(digit)
        residual = (residual-digit)//m
    coeff.extend((residual, LEADING))
    assert sum(v*m**i for i,v in enumerate(coeff)) == n
    skew = max(10, isqrt(max(abs(coeff[1]), LEADING)//LEADING))
    return m, coeff, skew


def roots_table(coeff):
    bad = abs(LEADING*int(fmpz_poly(coeff).discriminant()))
    assert bad
    table = {}
    p = 1
    while (p := int(next_prime(p))) < (1 << LARGE_BITS):
        if bad % p:
            table[p] = sorted(int(r) for r,_ in fmpz_mod_poly_ctx(p)(coeff).roots())
    probes = []
    q = 2**20
    while len(probes) < 20:
        q = int(next_prime(q))
        roots = fmpz_mod_poly_ctx(q)(coeff).roots()
        if roots and bad % q:
            probes.append((q,min(int(r) for r,_ in roots)))
    return bad, table, probes


class Matrix:
    def __init__(self, probes):
        self.probes = probes
        self.points = []
        self.columns = {}
        self.basis = {}
        self.frequency = Counter()
        self.first = {}

    def add(self, a, b, rational, labels):
        flags = int(b != 0) | (int(rational < 0) << 1)
        for i,(q,r) in enumerate(self.probes):
            value = (LEADING*(a-b*r) if b else a) % q
            assert value
            flags |= int(pow(value, (q-1)//2, q) != 1) << (2+i)
        word = flags
        for lab in labels:
            j = self.columns.setdefault(lab, len(self.columns))
            word |= 1 << (len(self.probes)+2+j)
            self.frequency[lab] += 1
            if self.frequency[lab] == 1:
                self.first[lab] = labels
        trace = 1 << len(self.points)
        self.points.append((a,b))
        while word:
            pivot = word.bit_length()
            if pivot not in self.basis:
                self.basis[pivot] = (word,trace)
                return None
            x, reps = self.basis[pivot]
            word ^= x
            trace ^= reps
        return trace

    def choose(self, remaining, target):
        front = remaining[:BATCH]
        if not target:
            return front, 0
        scored = []
        for pos,(p,r) in enumerate(remaining[:LOOKAHEAD]):
            label = ('a',p,r)
            if self.frequency[label] == 1:
                alone = sum(self.frequency[k] == 1 for k in self.first[label])
                scored.append((alone,pos,(p,r)))
        preferred = [key for _,_,key in sorted(scored)[:BATCH]]
        picked = set(preferred)
        chosen = (preferred+[key for key in front if key not in picked])[:BATCH]
        return chosen, len(set(chosen)-set(front))


def square_root(matrix, trace, n, m, coeff, gp):
    rows = [row for i,row in enumerate(matrix.points) if trace >> i & 1]
    count = sum(b != 0 for _,b in rows)
    rat = prod(a-m*b if b else a for a,b in rows)
    assert rat > 0 and isqrt(rat)**2 == rat and count % 2 == 0
    x = isqrt(rat)*pow(LEADING, count//2, n) % n
    c0,c1,c2,_ = coeff
    commands = [f'F=z^3+({c2})*z^2+({c1*LEADING})*z+({c0*LEADING**2});',
                'nf=nfinit(F); Z=Mod(z,F); A=1;']
    for a,b in rows:
        commands.append(f'A*=({LEADING*a}-({b})*Z);' if b else f'A*={a};')
    commands += ['if(!nfeltissquare(nf,A,&S),print("NO");quit);',
                 's=lift(nfbasistoalg(nf,S));',
                 'if(Mod(s,F)^2!=A,error("wrong square root"));',
                 f'n={n}; d=gcd(denominator(s,1),n);',
                 'if(d>1,print("D ",d);quit);',
                 f'print(lift(subst(s,z,Mod({LEADING*m},n))));']
    res = subprocess.run([gp, '-qf', '-s', '120000000'], input='\n'.join(commands)+'\n',
                         text=True, capture_output=True, check=True)
    if res.stderr:
        raise RuntimeError(res.stderr)
    reply = res.stdout.strip()
    if reply == 'NO':
        return None
    if reply.startswith('D '):
        d = int(reply.split()[1])
        if 1 < d < n and n % d == 0:
            return dict(factor=d, source='denominator')
        return None
    y = int(reply)
    assert (x*x-y*y) % n == 0
    for z in (x-y,x+y,x):
        d = gcd(z,n)
        if 1 < d < n:
            return dict(factor=d, x=x, y=y, source='square')
    return None


def run(n, arm, las, makefb, gp, folder):
    start = perf_counter()
    m, coeff, skew = polynomial(n)
    bad, table, probes = roots_table(coeff)
    remaining = [(p,r) for p,roots in table.items() if p >= FIRST_Q for r in roots]
    poly, fb = folder/'n.poly', folder/'roots'
    poly.write_text(f'n: {n}\nskew: {skew}\nY0: {-m}\nY1: 1\n'+
                    ''.join(f'c{i}: {c}\n' for i,c in enumerate(coeff)))
    subprocess.run([makefb,'-poly',poly,'-lim',str(LIMIT),'-maxbits',str(LARGE_BITS),
                    '-out',fb,'-t','1'], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, check=True)
    matrix = Matrix(probes)
    for p, rr in table.items():
        if len(rr) == 3:
            assert matrix.add(p,0,p,{('r',p)}|{('a',p,r) for r in rr}) is None
    setup = perf_counter()-start
    points = set()
    counters = Counter()
    sieve_seconds = scheduling_seconds = sqrt_seconds = 0
    pending = []
    cmd = [las,'-poly',poly,'-fb1',fb,'-lim0',str(LIMIT),'-lim1',str(LIMIT),
           '-lpb0',str(LARGE_BITS),'-lpb1',str(LARGE_BITS),'-mfb0','20','-mfb1','20',
           '-I','9','-t','1','-sqside','1','-todo',folder/'todo','-out',folder/'rels']
    for epoch in range(MAX_BATCHES):
        if not remaining:
            break
        tick = perf_counter()
        chosen, changed = matrix.choose(remaining, arm=='target' and epoch>0)
        picked = set(chosen)
        remaining = [v for v in remaining if v not in picked]
        (folder/'todo').write_text(''.join(f'1 {p} {r}\n' for p,r in chosen))
        scheduling_seconds += perf_counter()-tick
        tick = perf_counter()
        subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, check=True)
        sieve_seconds += perf_counter()-tick
        counters.update(batches=1, lattices=len(chosen), reordered=changed)
        for line in (folder/'rels').read_text().splitlines():
            if not line or line.startswith('#'):
                continue
            pt,rat,alg = line.split(':')
            a,b = map(int,pt.split(','))
            if (a,b) in points:
                continue
            points.add((a,b))
            rp,ap = ([int(v,16) for v in entry.split(',') if v] for entry in (rat,alg))
            rz = a-m*b
            az = ((coeff[3]*a+coeff[2]*b)*a+coeff[1]*b*b)*a+coeff[0]*b**3
            assert abs(rz) == prod(rp) and abs(az) == prod(ap)
            labels = {('r',p) for p,e in Counter(rp).items() if e % 2}
            labels.update(('a',p,a*pow(b,-1,p)%p) for p,e in Counter(ap).items()
                          if e % 2 and bad % p)
            dep = matrix.add(a,b,rz,labels)
            if dep is None:
                continue
            pending.append(dep)
            counters['dependencies'] += 1
            if arm in ('surplus', 'shortest') and len(pending)<8:
                continue
            if arm == 'shortest':
                pending.sort(key=int.bit_count)
            for trace in pending:
                tick = perf_counter()
                result = square_root(matrix,trace,n,m,coeff,gp)
                sqrt_seconds += perf_counter()-tick
                counters['sqrt_tries'] += 1
                counters['sqrt_rows'] += trace.bit_count()
                if result:
                    return dict(split=True, n=n, arm=arm, **result, **counters, rows=len(points),
                                seconds=perf_counter()-start, setup_seconds=setup,
                                sieve_seconds=sieve_seconds, scheduling_seconds=scheduling_seconds,
                                sqrt_seconds=sqrt_seconds)
            pending.clear()
    return dict(split=False,n=n,arm=arm,**counters,rows=len(points),seconds=perf_counter()-start)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--las',type=Path,required=True)
    ap.add_argument('--makefb',type=Path,required=True)
    ap.add_argument('--gp',required=True)
    ap.add_argument('--cohort',default='holdout')
    ap.add_argument('--bits',nargs='+',type=int,default=[84,96])
    ap.add_argument('--instances',type=int,default=8)
    ap.add_argument('--repeats',type=int,default=1)
    ap.add_argument('--arms',nargs='+',default=['ordinary','target','surplus','shortest'],choices=['ordinary','target','surplus','shortest'])
    args=ap.parse_args()
    cpu=min(os.sched_getaffinity(0))
    os.sched_setaffinity(0,{cpu})
    for rep in range(args.repeats):
        cases=[(bits,index) for bits in args.bits for index in range(args.instances)]
        random.Random(1993+rep).shuffle(cases)
        for bits,index in cases:
            n=instance(bits,index,args.cohort)
            arms=args.arms[:]
            random.Random(f'{bits}/{index}/order').shuffle(arms)
            if rep%2:
                arms.reverse()
            for arm in arms:
                with tempfile.TemporaryDirectory() as tmp:
                    res=run(n,arm,args.las,args.makefb,args.gp,Path(tmp))
                print(json.dumps(dict(bits=bits,index=index,repeat=rep,cpu=cpu,**res)),flush=True)
