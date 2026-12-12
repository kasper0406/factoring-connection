"""Finite exclusion checks on the public RSA puzzle list in rsa-open.txt."""
from math import isqrt, prod
from pathlib import Path
import sys

import sympy as sp


def inputs():
    path = Path(__file__).with_name("rsa-open.txt")
    values = {}
    for line in path.read_text().splitlines():
        label, decimal = line.split()
        label, n = int(label), int(decimal)
        assert label not in values and n > 0
        assert (n.bit_length() if label >= 1024 else len(decimal)) == label
        values[label] = n
    assert set(values) == {*range(280, 501, 10), 309, 617, 1024, 1536, 2048}
    assert len(set(values.values())) == 28
    return values


def reduce_rows(vals):
    """Integer LLL for [-vals | I]. Only the verified output basis matters."""
    n = len(vals)
    d, lam = [1], []
    for i, a in enumerate(vals):
        d.append(d[-1]+a*a)
        lam.append([a*b for b in vals[:i]])
    b = [[-v]+[int(i == j) for j in range(n)] for i,v in enumerate(vals)]
    k = 1
    while k < n:
        for j in range(k-1,-1,-1):
            if 2*abs(lam[k][j]) > d[j+1]:
                q = (lam[k][j]+d[j+1]//2)//d[j+1]
                lam[k][j] -= q*d[j+1]
                for i in range(j):
                    lam[k][i] -= q*lam[j][i]
                b[k] = [x-q*y for x,y in zip(b[k],b[j])]
        L = lam[k][k-1]
        if 4*(d[k+1]*d[k-1]+L*L) >= 3*d[k]*d[k]:
            k += 1
            continue
        b[k], b[k-1] = b[k-1], b[k]
        lam[k][:k-1], lam[k-1][:] = lam[k-1][:], lam[k][:k-1]
        for i in range(k+1,n):
            x, y = lam[i][k-1:k+1]
            lam[i][k-1] = (d[k-1]*y+L*x)//d[k]
            lam[i][k] = (d[k+1]*x-L*y)//d[k]
        d[k] = (d[k+1]*d[k-1]+L*L)//d[k]
        k = max(1,k-1)
    return b


def height_bound(x, u, degree):
    vals = [x**(i-j)*u**j for i in range(1,degree+1) for j in range(i+1)]
    B = sp.Matrix(reduce_rows(vals))
    assert abs(B[:,1:].det()) == 1
    assert B*sp.Matrix([1]+vals) == sp.zeros(len(vals),1)
    gram = B*B.T
    dets = [1]+[int(gram[:i,:i].det()) for i in range(1,B.rows+1)]
    lower = min(b//a for a,b in zip(dets,dets[1:]))
    e = isqrt(lower//B.cols).bit_length()-1
    assert all(b >= B.cols*2**(2*e)*a for a,b in zip(dets,dets[1:]))
    return e


def linear_possible(x, u, p):
    s = (2-u*pow(100,-1,p)) % p
    return (2*x-25*(s**3-5*s*s+7*s-2)-4*(s-1)) % p == 0


def possible(n, x, p, connected):
    # Test the scale-free quotient. A pole in the parameter gives residue 0.
    centre = x if connected else x+1
    if centre % p == 0:
        return True
    target = (centre**2-n)*pow(centre,-2,p) % p
    if target == 0:
        return True
    for v in range(p):
        if connected:
            t = (pow(6,-1,p)+6*v*v) % p
            q = (2*t*t-9*t-3)*pow(20,-1,p) % p
            twice, remainder = (t-7)*q+14, -48*(q-1)
        else:
            t = (3992*pow(1343,-1,p)-v*v*pow(87295,-1,p)) % p
            q = (2448*t*t+948*t+737)*pow(3185,-1,p) % p
            twice, remainder = -t*q, q-1
        if twice % p and (target*twice**2-4*remainder) % p == 0:
            return True
    return False


def main():
    data = inputs()
    if sys.argv[1:] == ["--rows"]:
        for label,n in data.items():
            print(label,n,isqrt(n))
        return
    assert len(sys.argv) == 1
    print("RSA label | conic exponent | cubic exponent")
    for label,n in data.items():
        x = isqrt(n)
        u = x*x-n
        assert any(not linear_possible(x,u,p) for p in (11,29))
        if all(possible(n,x,p,False) for p in (29,131)):
            assert label == 360
            assert ((x+1)%27, ((x+1)**2-n)%27) == (4,21)
        assert any(not possible(n,x,p,True) for p in (17,31,83))
        for offsets in [(10400,11648,16800,19968,13650,10752),
                        (-6480,-8640,-5184,-9720,6480)]:
            v = prod((x+i)**2-n for i in offsets)
            assert v < 0 or isqrt(v)**2 != v
        print(label,height_bound(x,u,2),height_bound(x,u,3),flush=True)
    print("28 inputs excluded from the three stated progressions and two fixed supports")


if __name__ == "__main__":
    main()
