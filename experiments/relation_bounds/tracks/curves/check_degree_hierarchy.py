"""Least univariate gcd-test degree over Q and finite specialisation checks."""
from math import gcd, prod
import sympy as sp

t, Z = sp.symbols("t Z")


def projected(f, x):
    """Minimal polynomial via elimination. Cross-check by linear algebra."""
    res = sp.Poly(sp.resultant(f,Z-x,t), Z, domain=sp.ZZ)
    factors = res.factor_list()[1]
    assert len(factors)==1
    p, e = factors[0]
    assert p.degree()*e == sp.degree(f,t)
    assert sp.rem(p.as_expr().subs(Z,x),f,t,domain=sp.QQ)==0
    cols = []
    rem = 1
    for _ in range(p.degree()):
        r = sp.Poly(rem,t)
        cols.append([r.nth(j) for j in range(sp.degree(f,t))])
        rem = sp.rem(rem*x,f,t,domain=sp.QQ)
    assert sp.Matrix(cols).rank()==p.degree()
    return p.as_expr()


def classify(n, x):
    """Return one minimal polynomial split, or None if none exists."""
    trace = []
    for f, _ in sp.factor_list(n,t)[1]:
        p = projected(f,x)
        common = sp.gcd(n,p.subs(Z,x),t)
        if 0 < sp.degree(common,t) < sp.degree(n,t):
            trace.append(p)
    return min(trace,key=lambda p: sp.degree(p,Z),default=None)


def degree(h):
    return sp.degree(h,Z) if h is not None else None


def two_rows(d):
    k = d//2
    y, z = 2*t+1, 6*t if k==1 else 2*t**k
    D = 3*y**(d%2)
    x = sp.expand((D*(z*z-y*y)-3)/2)
    n = sp.expand((x+1)**2-D*y*y)
    f = [sp.expand((D*(z+sign*y)**2-1)/2) for sign in (-1,1)]
    assert sp.expand(prod(f)-n)==0 and n.subs(t,0)==1
    assert all(sp.Poly(a,t).is_irreducible for a in f)
    test = classify(n,x)
    assert degree(test)==d
    # Deliberately test generic factors as well as the actual integer gcds.
    hits = units = 0
    for j in range(6,607,6):
        base, N = int(x.subs(t,j)), int(n.subs(t,j))
        assert base*base<N<(base+1)**2 and N%2
        a, b = (base+1)**2-N, (base+2)**2-N
        assert a%3==0 and a%9 and b>0
        root = int((D*y*z).subs(t,j))
        assert root**2==a*b
        A = (base+1)*(base+2)
        assert [gcd(A-root,N), gcd(A+root,N)]==[int(v.subs(t,j)) for v in f]
        units += gcd(2*A,N)==1
        hits += 1<gcd(int(test.subs(Z,base)),N)<N
    assert hits==101 and units>0
    if d==3:
        assert n.subs(t,12)==29227958569
        assert gcd(8*170961**3+12*170961**2-75*170961-80,29227958569)==82837
    print(f"d={d} minimal_degree={degree(test)} proper={hits}/101 unit={units}/101")


def main():
    for d in range(2,11):
        two_rows(d)
    for name,x,u,expected in (
        ("five",4*t*t+43*t-30,-4800*t,1),
        ("six",3*t*t+436*t-4368,-6988800*t,2),
        ("hidden",100*t**4-25*t**2-9,60+400*t**2-2*(100*t**4-25*t**2-9)-1,None),
    ):
        n = sp.expand(x*x-u)
        test = classify(n,x)
        assert degree(test)==expected
        print(name, "projected degrees", sorted(int(degree(projected(f,x)))
              for f,_ in sp.factor_list(n,t)[1]), "minimal degree", expected)
    # A repeated input factor may split even with one projected polynomial.
    assert degree(classify((t*t+1)**2,t))==2
    assert classify((t*t+1)**2,(t*t+1)**2) is None
    print("multiplicity controls passed")


if __name__ == "__main__":
    main()
