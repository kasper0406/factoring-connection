"""End-to-end tests for discover_parabola. Only N enters the search."""
from functools import lru_cache
from math import gcd, isqrt, prod
import sympy as sp

from discover_parabola import T, decode, discover, endpoints, relation


@lru_cache(None)
def prime_certificate(p):
    # Untrusted factorisation of p-1 followed by recursive Lucas verification.
    if p == 2:
        return True
    assert p>2 and p%2==1
    pieces = sp.factorint(p-1)
    assert prod(q**v for q,v in pieces.items())==p-1
    for q in pieces:
        assert prime_certificate(int(q))
    for a in range(2,1000):
        if pow(a,p-1,p)==1 and all(gcd(pow(a,(p-1)//int(q),p)-1,p)==1
                                   for q in pieces):
            return True
    raise AssertionError("no order certificate found")


def check_input(n, offsets, method, end=None):
    result = discover(n)
    assert result is not None
    d, how, last = result
    assert how==method and (end is None or end==last)
    assert 1<d<n and n%d==0
    # Independent verifier with access to the hidden support.
    x = isqrt(n)
    A = prod(x+i for i in offsets)
    assert gcd(2*A,n)==1
    values = [(x+i)**2-n for i in offsets]
    subsets = [1]
    for a in values:
        assert a>0
        subsets += [v*a for v in subsets]
    assert all(isqrt(v)**2!=v for v in subsets[1:-1])
    B = isqrt(subsets[-1])
    assert B*B==subsets[-1]
    assert {d,n//d}=={gcd(n,A-B),gcd(n,A+B)}
    print(f"bits={n.bit_length()} method={how} endpoint={last} support={offsets}")
    return d


def path_input(w, coeffs):
    a,b,c,f,e = coeffs
    X = a*w**4+b*w*w+c
    return X**2-f*w*w-e


def main():
    hidden = (100,-25,-8,400,60)
    support = (1,5,6,9,11)
    small = path_input(39,hidden)
    assert discover(small) is None
    print("small countercheck",small.bit_length(),"bits, shorter unrelated relation chosen")
    n = 1083714705883517150029414004357114029
    d = check_input(n,support,"quadratic lift",(1,11,60))
    assert prime_certificate(d) and prime_certificate(n//d)
    print("prime certificates verified",min(d,n//d),max(d,n//d))
    x = isqrt(n)
    p,q,X,_ = decode(relation(x,x*x-n))
    assert (p,q)==(-2,1)
    assert list(endpoints(sp.expand(X.subs(T,T-1)+1),2*n)) == [
        (0,0),(4,20),(5,40),(8,80),(10,60),(6,sp.Rational(80,3))]
    # Different paths. Last root, witness and factors are unknown to discover.
    for j,coeffs,moves in (
        (5,hidden,support),
        (5,(60500,-605,-52,121000,2640),(1,21,23,26,45)),
        (4,(4,-5,-25,288,504),(1,9,10,17,37)),
        (0,(5292,-147,-13,5292,168),(1,7,8,10,15)),
    ):
        n = path_input(10**32+j,coeffs)
        check_input(n,moves,"quadratic lift",(1,moves[-1],coeffs[-1]))
    check_input(path_input(10**44+2129,hidden),support,"quadratic lift",(1,11,60))
    w = 10**35+9
    check_input((4*w*w+43*w-30)**2+4800*w,(120,80,75,96,150),"rational factor")
    w = 10**35+1
    check_input((3*w*w+436*w-4368)**2+6988800*w,
                (10400,11648,16800,19968,13650,10752),"rational factor")
    # Outside the promise, any returned split must still be correct.
    for n in (97,101,103,10**40+17,10**50,2**127-1):
        res = discover(n)
        assert res is None or (1<res[0]<n and n%res[0]==0)
    print("six unrestricted controls passed")


if __name__=="__main__":
    main()
