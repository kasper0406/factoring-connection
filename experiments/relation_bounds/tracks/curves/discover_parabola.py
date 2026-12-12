"""Recover a small parabola and try to split N. Python 3.10+ and SymPy.

The input to discover is just N. The decoder takes no offsets, curve or factors.
A return value of None is inconclusive. See discover-parabola.md for the promise.
"""
from fractions import Fraction
from math import gcd, isqrt, lcm
import sympy as sp

T, Z = sp.symbols("T Z")


def dot(u,v):
    return sum(a*b for a,b in zip(u,v))


def gram(rows):
    orth, mu, norms = [], [], []
    for row in rows:
        coeff = [dot(row,q)/n for q,n in zip(orth,norms)]
        w = [Fraction(a)-sum(b*q[i] for b,q in zip(coeff,orth))
             for i,a in enumerate(row)]
        orth.append(w)
        mu.append(coeff)
        norms.append(dot(w,w))
    return mu,norms


def relation(x,u):
    """LLL with exact fractions, delta=3/4. Order 1,x,u,x²,xu,u²."""
    return short_relation([x,u,x*x,x*u,u*u])


def short_relation(vals):
    """First LLL vector for integer relations on (1, *vals)."""
    rank = len(vals)
    rows = [[-a]+[int(i==j) for j in range(rank)] for i,a in enumerate(vals)]
    reduced = lll_rows(rows)
    assert all(dot(row,[1]+vals)==0 for row in reduced)
    return tuple(reduced[0])


def lll_rows(rows):
    """Reduce a full rank integer row basis in place, using exact fractions."""
    rank = len(rows)
    k = 1
    while k < rank:
        mu,norms = gram(rows[:k+1])
        for j in reversed(range(k)):
            r = round(mu[k][j])
            if r:
                rows[k] = [a-r*b for a,b in zip(rows[k],rows[j])]
                for i in range(j):
                    mu[k][i] -= r*mu[j][i]
                mu[k][j] -= r
        if norms[k] >= (Fraction(3,4)-mu[k][k-1]**2)*norms[k-1]:
            k += 1
        else:
            rows[k],rows[k-1] = rows[k-1],rows[k]
            k = max(1,k-1)
    mu,norms = gram(rows)
    assert all(abs(a)<=Fraction(1,2) for row in mu for a in row)
    assert all(norms[i]>=(Fraction(3,4)-mu[i][i-1]**2)*norms[i-1]
               for i in range(1,rank))
    return rows


def decode(row):
    c,d,e,f,g,h = row
    if not h or 4*f*h!=g*g:
        return None
    slope = sp.Rational(-g,2*h)
    if d+e*slope==0:
        return None
    p,q = map(int,slope.as_numer_denom())
    xpoly = sp.expand(-(h*(T/q)**2+e*T/q+c)/(d+e*slope))
    upoly = sp.expand(T/q+slope*xpoly)
    return p,q,xpoly,upoly


def endpoints(X, bound):
    """Yield the last offset relative to the anchor and the unmatched root."""
    c,b,a = [X.coeff(T,i) for i in range(3)]
    yield 0,sp.Integer(0)
    used = {0}
    u,v = 0,-2*c
    while v.is_Integer and abs(v)<=bound and v not in used:
        used.add(v)
        root = -(1+2*b*v)/(2*a*v)-u*v
        yield int(v),root
        u,v = v,sp.cancel(root/v)


def rational_sqrt(value):
    top,bot = map(int,value.as_numer_denom())
    if top<0:
        return None
    a,b = isqrt(top),isqrt(bot)
    return sp.Rational(a,b) if a*a==top and b*b==bot else None


def norm_candidates(M, s, value):
    """Find g with g(T)^2-M(T+s) a constant times T times a square."""
    m0,m1,m2,m3,m4 = sp.Poly(M.subs(T,T+s),T).all_coeffs()[::-1]
    b = rational_sqrt(m0)
    a = rational_sqrt(m4)
    if b is None or a is None:
        return
    for v in sorted({b,-b}):
        disc = (Z**2+2*a*v-m2)**2-4*(2*a*Z-m3)*(2*v*Z-m1)
        # The middle coefficient of the quotient contains Z^2, so the
        # discriminant is quartic in the unknown middle coefficient.
        for z in sp.Poly(disc,Z,domain=sp.QQ).ground_roots():
            yield a*(value-s)**2+z*(value-s)+v


def discover(N):
    """Return a proper divisor, method and (when applicable) path endpoint."""
    if N<3:
        raise ValueError("N must be at least three")
    x = isqrt(N)
    u = x*x-N
    data = decode(relation(x,u))
    if data is None:
        return None
    p,q,xpoly,upoly = data
    t = q*u-p*x
    assert xpoly.subs(T,t)==x and upoly.subs(T,t)==u
    M = sp.Poly(xpoly*xpoly-upoly,T,domain=sp.QQ)
    den = lcm(*(int(v.q) for f in (xpoly,upoly)
                for v in sp.Poly(f,T,domain=sp.QQ).all_coeffs()))
    for v in (den, int(M.LC().p)):
        g = gcd(N,v)
        if 1<g<N:
            return g,"coefficient",None
    _,factors = M.clear_denoms(convert=True)[1].factor_list()
    if sum(e for f,e in factors)>1:
        for f,e in factors:
            g = gcd(N,int(f.eval(t)))
            if 1<g<N:
                return g,"rational factor",None
        return None
    if q!=1 or p%2:
        return None
    anchor = -p//2
    X = sp.expand(xpoly.subs(T,T-anchor**2)+anchor)
    actual = t+anchor**2
    shifted = sp.expand(X**2-T)
    for v,s in endpoints(X,2*N):
        for center in norm_candidates(shifted,s,actual):
            root = rational_sqrt(center**2-N)
            if root is None:
                continue
            for z in (center+root,center-root):
                for part in z.as_numer_denom():
                    g = gcd(N,int(part))
                    if 1<g<N:
                        return g,"quadratic lift",(anchor,anchor+v,s)
    return None


if __name__=="__main__":
    import sys
    print(discover(int(sys.argv[1])))
