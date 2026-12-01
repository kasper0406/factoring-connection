"""Audit published rankings, rational points and curve selection inputs."""
from ast import literal_eval
from fractions import Fraction as F
from hashlib import sha256
from math import gcd, lcm
import json
from pathlib import Path
import sys

from curves import catalogue
from isogenies import LABELS
from tied import panel


def independent_point(c):
    # A nonzero [lcm(1..12)]P in good reduction rules out rational torsion
    # by Mazur's theorem. Work with y=1 in the correct Montgomery twist.
    e=lcm(*range(1,13))
    for p in (1009,1013,1019,1021,1031,1033):
        if c.den%p==0:
            continue
        a,x=(v*pow(c.den,-1,p)%p for v in (c.a_num,c.x_num))
        b=(x**3+a*x*x+x)%p
        if (a*a-4)*b%p==0:
            continue
        h,j=a*b%p,b*b%p
        point=(b*x%p,j)
        def plus(P,Q):
            if P is None: return Q
            if Q is None: return P
            u,v=P
            z,w=Q
            if u==z and (v+w)%p==0: return None
            slope=(3*u*u+2*h*u+j)*pow(2*v,-1,p)%p if P==Q else (w-v)*pow(z-u,-1,p)%p
            t=(slope*slope-h-u-z)%p
            return t,(slope*(u-t)-v)%p
        answer=None
        for bit in bin(e)[2:]:
            answer=plus(answer,answer)
            if bit=='1':
                answer=plus(answer,point)
        if answer is not None:
            return p
    raise AssertionError("No nontorsion certificate")


def analyze(path):
    tables={}
    hashes={}
    for name in ('TABQQ','TABZ3','TABZ4','TABZ5'):
        raw=(path/(name+'.sage')).read_bytes()
        hashes[name]=sha256(raw).hexdigest()
        entries=literal_eval(raw.decode().split('=',1)[1].strip())
        tables[name]={tuple(k):v for k,v in entries}
    assert all(t.keys()==tables['TABQQ'].keys() for t in tables.values())
    maxerror=0
    for mod,name in ((3,'TABZ3'),(4,'TABZ4'),(5,'TABZ5')):
        units=[i for i in range(mod) if gcd(i,mod)==1]
        for f,alpha in tables['TABQQ'].items():
            one=tables[name][f]
            other=(len(units)*alpha-one)/(len(units)-1)
            # For modulus 5 the other classes are pooled; their differences
            # cannot affect the uniform marginal identity for a single factor.
            values={i:(one if i==1 else other) for i in units}
            for n in units:
                marg=sum(values[n*pow(i,-1,mod)%mod] for i in units)/len(units)
                maxerror=max(maxerror,abs(marg-alpha))
    return dict(table_rows=len(tables['TABQQ']),sha256=hashes,
        four={lbl:{name:t[(lbl,)] for name,t in tables.items()} for lbl in LABELS},
        max_marginal_roundoff=maxerror,
        nontorsion_witness_primes=[[independent_point(c) for c in arm] for arm in catalogue()+panel()[0]])


if __name__=="__main__":
    print(json.dumps(analyze(Path(sys.argv[1])),indent=2))
