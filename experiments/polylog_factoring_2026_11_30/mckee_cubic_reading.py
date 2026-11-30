"""Compare the cubic theta reading with a factor-blind composite-power polynomial test."""
import argparse
from collections import Counter
import json
from math import gcd

from flint import fmpz_mod_poly_ctx
from gmpy2 import jacobi
from sympy import factorint

from mckee_theta_characters import completed_points, presentation, representations

D = 233


def power_coeffs(n, exponent):
    ring = fmpz_mod_poly_ctx(n)
    x = ring([0,1])
    f = x**3+5*x+4
    return [int(c) for c in (x.pow_mod(exponent,f)-x).coeffs()]


def trim(poly):
    while poly and not poly[-1]:
        poly.pop()
    return poly


def gcd_degree(n, coeffs):
    left, right = [4,5,0,1], trim(coeffs)
    while right:
        leading = right[-1]
        common = gcd(leading,n)
        if common != 1:
            return dict(factor=common)
        inverse = pow(leading,-1,n)
        while len(left)>=len(right):
            offset = len(left)-len(right)
            scale = left[-1]*inverse % n
            for i,c in enumerate(right):
                left[i+offset] = (left[i+offset]-scale*c)%n
            trim(left)
        left,right = right,left
    return dict(degree=len(left)-1)


def blind(n,forms):
    trace = 0
    cache = {}
    for (t,),form in forms.items():
        k = form[0]
        if k not in cache:
            cache[k] = completed_points(n,D,k)[0]
        count = len(representations(form,cache[k],n))
        # Sum twice the real part of the order-three character, then normalize.
        trace += (2 if t%3 == 0 else -1)*count
    assert trace%4 == 0
    return trace//4, [gcd_degree(n,power_coeffs(n,n**j)) for j in (1,2,3)]


def run(gp, extended):
    orders,forms = presentation(gp,D)
    assert orders == [12]
    interval = range(8004,80001,4) if extended else range(4,8001,4)
    for a in interval:
        n = a*a+D
        factors = factorint(n)
        if len(factors)!=2 or sum(factors.values())!=2:
            continue
        p,q = sorted(factors)
        if q>=2*p or gcd(2*D,n)!=1:
            continue
        # Only the input screen and the subsequent independent check use p,q.
        reading, probes = blind(n,forms)
        degrees = [gcd_degree(v,power_coeffs(v,v))['degree'] for v in (p,q)]
        assert degrees[0] == degrees[1] and degrees[0] in (0,3)
        assert reading == 1+degrees[0]*degrees[1]//3
        for j,probe in enumerate(probes,1):
            actual = [gcd_degree(v,power_coeffs(v,n**j))['degree'] for v in (p,q)]
            if 'factor' in probe:
                assert probe['factor'] in (p,q)
            else:
                assert actual == [probe['degree']]*2
        symbol = int(jacobi(2*a,n))
        assert symbol == jacobi(a,D)
        yield dict(n=n,a=a,reading=reading,local_roots=degrees[0],probes=probes,conjugate_symbol=symbol)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gp',default='gp')
    parser.add_argument('--summary')
    parser.add_argument('--extended',action='store_true')
    args = parser.parse_args()
    if args.summary:
        with open(args.summary) as source:
            rows = [json.loads(line) for line in source]
        for reading in (1,4):
            selected = [r for r in rows if r['reading']==reading]
            print(reading,len(selected),'gcd degrees or factor, j=1,2,3:',
                  [dict(Counter(r['probes'][j].get('degree','factor') for r in selected)) for j in range(3)],
                  'all three constant:',sum(all(s.get('degree') == 0 for s in r['probes']) for r in selected),
                  'conjugate symbol:',dict(Counter(r['conjugate_symbol'] for r in selected)))
    else:
        for row in run(args.gp,args.extended):
            print(json.dumps(row),flush=True)
