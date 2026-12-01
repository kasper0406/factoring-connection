"""Paired ECM stage-one timings and a prime-field correctness check."""
import argparse
import csv
import hashlib
import json
import os
import random
import statistics
import subprocess
from functools import cache
from math import gcd, lcm
from pathlib import Path

from flint import fmpz

ARMS = ('prac','lucas','flat','packed')
BOUNDS = (700,2200,6700,16000)
SIZES = (192,384)
N_INPUTS = 6
ROUNDS = 5


def seeded(*fields):
    digest = hashlib.sha256(("/".join(map(str,fields))).encode()).digest()
    return random.Random(int.from_bytes(digest,'big'))


def prime(bits, rng):
    # Top two bits guarantee the intended product bit length.
    while True:
        v = (3<<(bits-2)) | rng.getrandbits(bits-2) | 1
        if fmpz(v).is_prime():
            return v


def curve(n, rng):
    # Montgomery form for Suyama parametrization.
    while True:
        sigma = rng.randrange(6,n)
        u, v = (sigma*sigma-5)%n, 4*sigma%n
        if gcd(4*u*v,n)!=1:
            continue
        x = pow(u,3,n)*pow(pow(v,3,n),-1,n)%n
        a = ((v-u)**3*(3*u+v)*pow(4*u**3*v,-1,n)-2)%n
        if gcd((a*a-4)*(x**3+a*x*x+x),n)==1:
            return a,x


def timed_inputs():
    for bound in BOUNDS:
        for size in SIZES:
            for i in range(N_INPUTS):
                rng = seeded("stage1-independent-v1",bound,size,i)
                p,q=prime(size//2,rng),prime(size//2,rng)
                assert p!=q and (p*q).bit_length()==size
                a,x=curve(p*q,rng)
                yield bound,size,i,p,q,a,x


def oracle_inputs():
    sizes = [(9,31),(13,29),(18,26),(19,19),(27,27)]
    for i in range(40):
        rng=seeded("stage1-oracle-v1",i)
        pbits,qbits=sizes[i%len(sizes)]
        p,q=prime(pbits,rng),prime(qbits,rng)
        if p==q:
            q=prime(qbits,rng)
        assert p!=q
        a,x=curve(p*q,rng)
        yield (256,700,1024,2200)[i%4],i,p,q,a,x


@cache
def exponent(bound):
    return lcm(*range(1,bound+1))


def prime_answer(p,a,x,e):
    # Affine on B*y^2 = x^3+A*x^2+x with base y=1. Change coordinates
    # X=B*x, Y=B^2*y to get Y^2=X^3+A*B*X^2+B^2*X over F_p.
    b=(x**3+a*x*x+x)%p
    h=a*b%p
    j=b*b%p
    def add(P,Q):
        if P is None: return Q
        if Q is None: return P
        u,v=P
        w,z=Q
        if u==w:
            if (v+z)%p==0: return None
            slope=(3*u*u+2*h*u+j)*pow(2*v,-1,p)%p
        else:
            slope=(z-v)*pow(w-u,-1,p)%p
        new=(slope*slope-h-u-w)%p
        return new, (slope*(u-new)-v)%p
    base=(b*x%p,b*b%p)
    answer=None
    for bit in bin(e)[2:]:
        answer=add(answer,answer)
        if bit=='1':
            answer=add(answer,base)
    return None if answer is None else answer[0]*pow(b,-1,p)%p


def independent(bound,p,q,a,x):
    u,v=[prime_answer(r,a%r,x%r,exponent(bound)) for r in (p,q)]
    if u is None or v is None:
        return (p if u is None else 1)*(q if v is None else 1),0
    return 1,u+p*((v-u)*pow(p,-1,q)%q)


def run(root,arm,bound,n,a,x,reps):
    native=arm in ('lucas','prac')
    method='stock' if native else str(root/'plans'/f'{bound}-{arm}.bin')
    cwd=root/('stock' if arm=='lucas' else 'optimized')
    assert (cwd/'Lchain_codes.dat').exists()==(arm=='lucas')
    result=subprocess.run([root/'bench',method,str(bound),str(n),str(a),str(x),str(reps)],
                          cwd=cwd,check=True,capture_output=True,text=True)
    rows=[tuple(map(int,line.split())) for line in result.stdout.splitlines()]
    assert len(rows)==reps and all(len(row)==4 for row in rows)
    return rows


def main(root,out):
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    checks=[]
    # Includes one independently computed two-field oracle per held-out cell
    # and a separate small-factor set with frequent hits.
    for bound,i,p,q,a,x in oracle_inputs():
        oracle=independent(bound,p,q,a,x)
        arms={arm:run(root,arm,bound,p*q,a,x,1)[0][2:] for arm in ARMS}
        checks.append(dict(kind='small',bound=bound,case=i,n=str(p*q),p=str(p),q=str(q),
                           A=str(a),x=str(x),expected=oracle,arms=arms))
    cases=list(timed_inputs())
    refs={}
    for bound,size,i,p,q,a,x in cases:
        if i==0:
            refs[bound,size,i]=independent(bound,p,q,a,x)
    rng=seeded('stage1-timing-order-v1')
    with (out/'timings.csv').open('w') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(['bound','bits','case','round','order','arm','cpu_ns','wall_ns'])
        known={}
        for r in range(ROUNDS):
            rng.shuffle(cases)
            for bound,size,i,p,q,a,x in cases:
                k=bound,size,i
                arms=list(ARMS)
                rng.shuffle(arms)
                for order,arm in enumerate(arms):
                    rows=run(root,arm,bound,p*q,a,x,4)
                    outputs={row[2:] for row in rows}
                    assert len(outputs)==1
                    answer=outputs.pop()
                    if r==0:
                        known.setdefault(k,{})[arm]=answer
                    else:
                        assert known[k][arm]==answer
                    # Warm the code and data once within each arm/process.
                    cpu,wall=(statistics.median(row[j] for row in rows[1:]) for j in (0,1))
                    writer.writerow([*k,r,order,arm,cpu,wall])
            f.flush()
    for bound,size,i,p,q,a,x in sorted(cases):
        k=bound,size,i
        checks.append(dict(kind='timed',bound=bound,bits=size,case=i,n=str(p*q),
                           p=str(p),q=str(q),A=str(a),x=str(x),
                           expected=refs.get(k),arms=known[k]))
    records = [json.dumps(c, separators=(',', ':')) for c in checks]
    (out/'checks.json').write_text('[\n' + ',\n'.join(records) + '\n]\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    parser.add_argument('out',type=Path)
    args=parser.parse_args()
    main(args.root.resolve(),args.out.resolve())
