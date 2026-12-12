"""Exact polynomial and integer checks for the five-row conic. Python 3.10+."""
from math import gcd, isqrt, prod

SHIFTS = (0, 72, -72, -144, 54)
BAD = 2 * 3 * 11 * 19
WITNESSES = (13, 71, 53, 37)
STEP = BAD * prod(WITNESSES)**2


def values(w):
    s = w*w
    x = (s-5)*(s+7)
    u = 864*(s+1)
    n = x*x-u
    r = [(x+z)**2 - n for z in SHIFTS]
    a = prod(x+z for z in SHIFTS)
    b = 746496*w*(s+1)*(s+7)*(s-11)*(s+10)
    q = s*s + 20*s + 19
    return x, u, n, r, a, b, q-6*w*(s+7), q+6*w*(s+7)


def factor_poly(w):
    x, u, n, r, a, b, f, g = values(w)
    s = w*w
    assert 864**2*(x+36) == u*u
    assert r == [864*(s+1), 144*(s+1)*(s+7), -144*(s+7)*(s-11),
                 -288*(s-11)*(s+10), 108*s*(s+10)]
    assert prod(r) == b*b and f*g == n
    # f and g are monic quartics, so division over Z is exact.
    # Divisibility checked separately by long division by each quartic.
    return a, b, f, g


def poly_mul(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, t in enumerate(a):
        for j, u in enumerate(b):
            c[i+j] += t*u
    return c


def monic_rem(p, q):
    assert q[-1] == 1
    r = list(p)
    while len(r) >= len(q):
        last = r.pop()
        for i in range(1,len(q)):
            r[-i] -= last*q[-i-1]
    return r + [0]*(len(q)-1-len(r))


def determinant(a):
    # Fraction-free Bareiss elimination.
    n = len(a)
    sign, den = 1, 1
    for i in range(n-1):
        j = next(j for j in range(i,n) if a[j][i])
        if i != j:
            sign *= -1
            a[i],a[j] = a[j],a[i]
        for j in range(i+1,n):
            for k in range(i+1,n):
                z = a[i][i]*a[j][k]-a[j][i]*a[i][k]
                assert z%den == 0
                a[j][k] = z//den
        den = a[i][i]
    return sign*a[-1][-1]


def certificates():
    # 21 values prove the degree <=20 polynomial identities by interpolation.
    for w in range(-10,11):
        factor_poly(w)
    f = [19,-42,20,-6,1]
    g = [19,42,20,6,1]
    n = poly_mul(f,g)
    a, b = [1], [0,746496]
    for c in (1,7,-11,10):
        b = poly_mul(b,[c,0,1])
    for z in SHIFTS:
        y = [z-35,0,2,0,1]
        a = poly_mul(a,y)
        res = abs(determinant([monic_rem([0]*j+n,y) for j in range(4)]))
        assert res > 0
        for p in (2,3,11,19):
            while res%p == 0:
                res //= p
        assert res == 1
    b += [0]*(len(a)-len(b))
    assert not any(monic_rem([s-t for s,t in zip(a,b)],f))
    assert not any(monic_rem([s+t for s,t in zip(a,b)],g))
    print("Polynomial checks and bad-prime certificates passed")


def inspect(w):
    x,u,n,r,a,b,f,g = values(w)
    assert w >= 8 and prod(r) == b*b and n == f*g
    unit = gcd(a,n)==1
    if gcd(n,BAD)==1:
        assert unit
    if unit and n%2:
        assert gcd(a-b,n)==f and gcd(a+b,n)==g
    minimal = True
    for mask in range(1,31):
        v = prod(v for j,v in enumerate(r) if mask>>j&1)
        if v>=0 and isqrt(v)**2 == v:
            minimal = False
    return minimal, unit and n%2 == 1


def main():
    certificates()
    for j in range(6):
        w = 8+j*STEP
        rows = values(w)[3]
        for i,p in enumerate(WITNESSES):
            assert [v%p==0 for v in rows] == [k in (i,i+1) for k in range(5)]
            assert rows[i]%(p*p) != 0 and rows[i+1]%(p*p) != 0
        assert inspect(w)==(True,True)
    print("Progression step", STEP)
    for w in (8,62,160):
        x,u,n,r,a,b,f,g = values(w)
        assert inspect(w)==(True,True)
        assert all(all(v%d for d in range(2,isqrt(v)+1)) for v in (f,g))
        print(f"w={w} x={x} N={n} = {f} * {g}")
    stats = [0]*4
    for w in range(8,10008):
        minimal, odd_units = inspect(w)
        stats[0]+=1
        stats[1]+=minimal
        stats[2]+=odd_units
        stats[3]+=minimal and odd_units
    print("all, minimal, odd with units, both",stats)


if __name__ == "__main__":
    main()
