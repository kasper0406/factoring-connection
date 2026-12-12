"""Exact interpolation and independent integer specialisations for finite-tests.md."""
from math import gcd
import sympy as sp

t, X, U = sp.symbols("t X U")


def coefficients(expr, f):
    r = sp.Poly(sp.rem(expr, f, t, domain=sp.QQ), t)
    return [r.nth(j) for j in range(sp.degree(f, t))]


def check(label, x, u, f, examples):
    d = sp.degree(x,t)
    n = sp.expand(x**2-u)
    assert sp.Poly(f,t).is_irreducible and sp.rem(n,f,t)==0
    lam = sp.expand(u).coeff(t,d)/sp.expand(x).coeff(t,d)
    V = U-lam*X
    terms = [sp.Integer(1), X, V]+([X*V] if d==3 else [])
    args = {X:x,U:u}
    cols = [coefficients(b.subs(args),f) for b in terms]
    M = sp.Matrix(cols).T
    if sp.degree(f,t)==d==3:
        assert M[:,:3].det()!=0
    vec = M.nullspace()[0]
    h = sp.Poly(sum(b*z for b,z in zip(terms,vec)),X,U)
    h = h.clear_denoms(convert=True)[1].primitive()[1].as_expr()
    ev = sp.expand(h.subs(args))
    assert ev!=0 and sp.degree(ev,t)<2*d and sp.rem(ev,f,t)==0
    univariate = sp.expand(h.subs(U,X**2))
    assert sp.degree(univariate,X)<=d
    hits = []
    for j in examples:
        val = int(n.subs(t,j))
        base = int(x.subs(t,j))
        a = gcd(val,int(h.subs({X:base,U:base**2-val})))
        b = gcd(val,int(univariate.subs(X,base)))
        assert 1<a==b<val
        hits.append(a)
    print(label, "degree", sp.degree(univariate,X), "proper gcds", hits)


check("five-cycle", 4*t**2+43*t-30, -4800*t, 4*t+3, [637,661,1001])
check("six-cycle", 3*t**2+436*t-4368, -6988800*t,
      3*t**2+196*t+2352, [1165223,1210719])
# Algebraic controls only. Both cubics in t^6-(t+1)^2 are irreducible.
for sign in (-1,1):
    check("cubic pair", t**3, (t+1)**2, t**3+sign*(t+1), [11,23,55])
# Linear V after cancelling the leading term. Here x^2-U=t^6-2t^3-t.
check("linear remainder", t**3+2, 6*t**3+t+4, t, [11,23,55])
