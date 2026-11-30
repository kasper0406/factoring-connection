"""Reciprocity weights for f of leading coefficient 31 squared."""

from math import gcd
from gmpy2 import iroot, jacobi

ELL = 31
LEADING = ELL**2


def square_cubic(n):
    if n % 4 != 1 or gcd(n, LEADING) != 1:
        raise ValueError('Requires odd N congruent to 1 modulo 4 and a unit leading coefficient.')
    m = int(iroot(n//LEADING, 3)[0])
    v = n - LEADING*m**3
    c0 = (v+m//2) % m - m//2
    v = (v-c0)//m
    c1 = (v+m//2) % m - m//2
    c2 = (v-c1)//m
    a = (-(3*LEADING*m+c2)-2+4) % 8 - 4
    if (c2+a) % ELL == 0:
        a += 8
    b = (1-(3*LEADING*m*m + 2*c2*m + c1)-a*m+4) % 8 - 4
    c0,c1,c2 = c0-b*m,c1+b-a*m,c2+a
    assert ((LEADING*m+c2)*m+c1)*m+c0 == n
    assert -(3*LEADING*m+c2) % 8 == 2
    assert (3*LEADING*m*m + 2*c2*m + c1) % 8 == 1
    assert 3*LEADING*m + c2 > 0 and 3*LEADING*m*m + 2*c2*m + c1 > 0
    assert c2 % ELL
    return m, [c0,c1,c2,LEADING]


def pole_weight(n,m,c2,a,b,v):
    """Whole contribution at 31; v=v_31(|homogeneous f(a,b)|), possibly zero."""
    assert gcd(n*c2,ELL) == 1 and gcd(a,b) == 1 and v >= 0
    infinity = int(jacobi(c2,ELL) == -1)
    if b % ELL == 0:
        return (v-2)*infinity
    if v == 0:
        return -2*infinity
    root = a * pow(b,-1,ELL) % ELL
    local = int(jacobi(m-root, ELL))
    assert local
    return v*int(local == -1) - 2*infinity


def verify_local(n,index,gp):
    """Check the closed pole formula using valuations in the maximal order."""
    import subprocess
    m,(c0,c1,c2,L) = square_cubic(n)
    points = [(a,b) for b in (1,2,31,31**2,31**3) for a in range(1,63) if gcd(a,b) == 1]
    src = [f'F=z^3+({c2})*z^2+({L*c1})*z+({L*L*c0}); K=nfinit(F);'
           f'p={ELL}; Z=Mod(z,F); t=Z/{L}; d={m}-t; P=idealprimedec(K,p);',
           f'for(i=1,#P,Q=P[i];v=idealval(K,d,Q);u=if(v<0,{L}*d,d);R=nfmodprinit(K,Q);'
           'w=nfmodpr(K,u,R);print(Q.e," ",Q.f," ",v," ",if(w^((p^Q.f-1)/2)==1,0,1)));',
           'print("ROWS");']
    for a,b in points:
        src.append(f'A={a}-({b})*t;print(vector(#P,i,idealval(K,A,P[i])));')
    ret = subprocess.run([gp,'-qf','-s','160000000'],input='\n'.join(src)+'\n',
                         text=True,capture_output=True,check=True)
    if ret.stderr:
        raise RuntimeError(ret.stderr)
    import json
    prime_data,row_data = ret.stdout.split('ROWS\n')
    primes = [tuple(map(int,line.split())) for line in prime_data.splitlines()]
    pole, = [i for i,Q in enumerate(primes) if Q[2]<0]
    assert primes[pole] == (1,1,-2,int(jacobi(c2,ELL)==-1))
    assert all(Q[2] == 0 for i,Q in enumerate(primes) if i != pole)
    with_finite,with_cancellation,square_tests = 0,0,0
    weights = []
    for (a,b),line in zip(points,row_data.splitlines(),strict=True):
        vals = json.loads(line)
        norm = abs(((L*a+c2*b)*a+c1*b*b)*a+c0*b**3)
        v = 0
        while norm % ELL == 0:
            v += 1
            norm //= ELL
        assert sum(Q[1]*t for Q,t in zip(primes,vals)) == v-2
        if b % ELL == 0:
            assert all(t == 0 for i,t in enumerate(vals) if i != pole)
        else:
            assert vals[pole] == -2
        with_finite += any(t != 0 for i,t in enumerate(vals) if i != pole)
        with_cancellation += vals[pole] > 0
        # The field reciprocity weight uses the residue-field character.
        ideal_weight = sum(Q[3]*t for Q,t in zip(primes,vals))
        row_weight = pole_weight(n,m,c2,a,b,v)
        assert (ideal_weight-row_weight) % 2 == 0
        weights.append((vals,ideal_weight,row_weight))
    # Compare half-weights whenever the collected ideal valuations cancel mod 2.
    # Half-weights may differ by an even number (inert degree-two special case).
    earlier = {}
    for vals,ideal_weight,row_weight in weights:
        key = tuple(t % 2 for t in vals)
        for old_ideal,old_row in earlier.get(key,[]):
            assert (old_ideal+ideal_weight-old_row-row_weight) % 4 == 0
            square_tests += 1
        earlier.setdefault(key,[]).append((ideal_weight,row_weight))
    return dict(n=n,index=index,m=m,coeff=[c0,c1,c2,L],places=primes,rows=len(points),
                finite_branch_rows=with_finite,pole_cancellations=with_cancellation,
                even_local_pairs=square_tests)


if __name__ == '__main__':
    import argparse
    import json
    from check_qs_split_character import make_prime
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--gp',default='gp')
    args = parser.parse_args()
    # The last two indices exercise a ramified finite branch with either character.
    for i in (*range(12),47,144):
        p = make_prime(32,90+i,0,3)
        q = make_prime(32,90+i,1,3 if i % 2 == 0 else 7)
        print(json.dumps(verify_local(p*q,i,args.gp)),flush=True)
