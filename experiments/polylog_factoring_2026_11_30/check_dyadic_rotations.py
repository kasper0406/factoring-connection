"""Compare the modulo-4 splitting sign's dyadic term with PARI local Hilbert symbols."""

import argparse
from itertools import islice, product
import json
from math import gcd
from pathlib import Path
import subprocess
from bench_cubic_root_choice import input_number
from bench_rotation_search import candidates
from mixed_dyadic import multiply, quartic_table, row_weight_builder


def shifted_residues(m, coeff):
    _,c1,c2,leading = coeff
    return (-(3*leading*m+c2) % 8, (3*leading*m*m+2*c2*m+c1) % 8)


def verify_field(n, m, coeff, gp):
    c0,c1,c2,leading = coeff
    def value(x):
        return ((leading*x+c2)*x+c1)*x+c0
    r, = [r for r in (1,3,5,7) if value(m-r) % 8 == 0]
    assert r in (1,5)
    extra = row_weight_builder(n,m,coeff)
    root512, = [t for t in range(512) if value(t) % 512 == 0]
    points = {(a,b) for a in range(-10,11) for b in range(1,8) if gcd(a,b) == 1}
    points.update((root512+2**k,1) for k in range(1,9))
    points = sorted(points)
    src = [f'F=z^3+({c2})*z^2+({leading*c1})*z+({leading**2*c0});'
           f'K=nfinit(F);t=Mod(z,F)/{leading};d={m}-t;P=idealprimedec(K,2);'
           'print(vector(#P,j,[P[j].e,P[j].f]));']
    expected = []
    for a,b in points:
        norm = abs(((leading*a+c2*b)*a+c1*b*b)*a+c0*b**3)
        val = (norm & -norm).bit_length()-1
        quad_sign = -1 if extra is not None and extra(a,b)%2 else 1
        expected.append((val, -1 if r == 5 and val % 2 else 1, quad_sign))
        src.append(f'A={a}-({b})*t;print(vector(#P,j,[idealval(K,A,P[j]),nfhilbert(K,d,A,P[j])]));')
    raw = subprocess.run([gp,'-qf','-s','160000000'], input='\n'.join(src)+'\n',
                         text=True, capture_output=True, check=True)
    if raw.stderr:
        raise RuntimeError(raw.stderr)
    data = [json.loads(line) for line in raw.stdout.splitlines()]
    assert sorted(data[0]) == [[1,1],[1,2]]
    linear = data[0].index([1,1])
    for observed, (v,sign,quad) in zip(data[1:], expected, strict=True):
        assert observed[linear] == [v,sign] and observed[1-linear] == [0,quad]
    return dict(n=n,m=m,coeff=coeff,shifted_mod8=shifted_residues(m,coeff), linear_root=r,
                rows=len(points), negatives=sum(sign<0 for v,sign,quad in expected),
                negative_quadratic=sum(quad<0 for v,sign,quad in expected), max_v2=max(v for v,sign,quad in expected))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gp', type=Path, default=Path('gp'))
    parser.add_argument('--mixed', action='store_true')
    args = parser.parse_args()
    table = quartic_table()
    assert all(table[multiply(x,y)] == (table[x]+table[y])%4 for x,y in product(table,repeat=2))
    for index in (0,1):
        n = input_number(64,index,'dyadic-local-v1')
        residues = (2,6) if args.mixed else (0,4)
        missing = set(product(residues,repeat=2))
        for m,coeff,_ in islice(candidates(n,961,2 if args.mixed else 4),400):
            key = shifted_residues(m,coeff)
            if key in missing:
                print(json.dumps(verify_field(n,m,coeff,args.gp)),flush=True)
                missing.remove(key)
            if not missing:
                break
        assert not missing
