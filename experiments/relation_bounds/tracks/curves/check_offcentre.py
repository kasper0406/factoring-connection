"""Connected cubic construction, elliptic parameter and integer checks."""
from math import gcd, isqrt, prod

import sympy as sp

from check_discovery import prime_certificate
from check_nodal_cubic import reduce_poly

a, p, u, j, w = sp.symbols("a p u j w")
R = sp.Rational
seed = {a: 3, p: 7}


def family():
    b = -R(5, 3)
    v = 3*a**3-a*a-7*a+1
    c = (p*v-4)/(4*p-v)

    def mark(r, s):
        return sp.factor(-(p*r*s+r+s+p)/(r*s+p*(r+s)+1))

    T, S = mark(a, b), mark(a, c)
    f = (u+1)*(u-T)*(u-S)
    Q = sp.Poly(sp.cancel((1-a*a)/(a+p)*(f/f.subs(u,-a)-1)/(u+a)), u)
    A, B, C = map(sp.factor, Q.all_coeffs())

    def row(r):
        return (u+r)*Q.as_expr()+(1-r*r)/(r+p)

    h = S-2+a-b
    assert sp.cancel(row(a)-A*f) == 0
    assert sp.cancel(row(b)-A*(u-1)*(u-T)*(u-h)) == 0
    quotient, rem = sp.div(row(c)/A, u-S, u, domain=sp.QQ.frac_field(a,p))
    assert rem == 0
    disc = sp.factor(sp.discriminant(quotient, u))
    L = 9*a**4-42*a**3+76*a*a-78*a+51
    B0 = -27*a**5+99*a**4-42*a**3-254*a*a+341*a-85
    K = 45*a**5-126*a**4+16*a**3+198*a*a-181*a+64
    G = L*p*p+B0*p+K
    assert sp.rem(disc.as_numer_denom()[0], G, p, domain=sp.QQ.frac_field(a)) == 0
    assert disc.as_numer_denom()[1].subs(seed) != 0
    scale = (a-1)*(a+1)*(3*a-7)
    D = (a-1)*(3*a-7)*(3*a+1)*(9*a-17)
    assert sp.expand(B0**2-4*L*K-scale**2*D) == 0
    z = 128/(a-1)
    assert sp.cancel(128**2*D/(a-1)**4-(z-144)*(z-96)*(z+96)) == 0
    assert (z.subs(seed), (128*(2*L*p+B0)/scale/(a-1)**2).subs(seed)) == (64,640)
    assert G.subs(seed) == 0
    labels = [sp.cancel((p*r+1)/(r+p)) for r in (1,-1,a,b,c)]
    assert [r.subs(seed) for r in labels] == [1,-1,R(11,5),-2,13]
    assert sp.cancel(labels[3]-(3-5*p)/(3*p-5)) == 0
    assert (S.subs(seed), T.subs(seed), h.subs(seed)) == (-R(5,2),5,R(1,6))
    print("cross identities and elliptic discriminant verified")
    return Q.as_expr().subs(seed), [r.subs(seed) for r in labels]


def elliptic():
    def rhs(x):
        return (x-144)*(x-96)*(x+96)

    x, y = 64, 640
    assert y*y == rhs(x)
    slope = R(3*x*x-288*x-96**2, 2*y)
    X = slope**2+144-2*x
    Y = slope*(x-X)-y
    assert (X,Y) == (160,512) and Y**2 == rhs(X)
    slope = (Y-y)/(X-x)
    Z = slope**2+144-X-x
    assert Z == -R(704,9) and (slope*(x-Z)-y)**2 == rhs(Z)
    print("P = (64, 640), 2P = (160, 512), x(3P) =", Z)


def local_checks(Q, X, V):
    assert Q == u**2/10-9*u/20-R(3,20)
    assert 10*Q.subs(u,R(1,6)) == -R(20,9)
    assert sp.legendre_symbol(-20,31) == -1
    base = reduce_poly(X*X-V, u, 31)
    assert base.degree() == 6 and base.is_irreducible
    p0 = 17
    row = V+2*j*X+j*j
    special = reduce_poly(row.subs(j,7),u,p0)
    assert special.degree() == 2 and special.is_irreducible
    rest = reduce_poly(sp.cancel(sp.discriminant(row,u)/(j-13)),j,p0)
    assert rest.degree() == 5 and not rest.ground_roots()
    graph = {}
    twice_x = reduce_poly(2*X,u,p0)
    for i in range(p0):
        roots = reduce_poly(row.subs(j,i),u,p0).ground_roots()
        if sum(roots.values()) == 3:
            graph[i] = [(int(y)%p0, (-int(twice_x.eval(y))-i)%p0) for y in roots]
    sizes = [len(graph)]
    while graph:
        graph = {i: edges for i,edges in graph.items()
                 if all(y == pow(6,-1,p0) or other in graph for y,other in edges)}
        assert len(graph) < sizes[-1]
        sizes.append(len(graph))
    assert sizes == [4,1,0]
    print("mod 31: irreducible sextic and nonsquare invariant")
    print("mod 17: outside split-label counts", sizes)


def example(Q, labels, X, V):
    D = 1080
    t = R(1,6)+6*w*w
    x = sp.Poly(D*(X.subs(u,t)+7), w, domain=sp.ZZ)
    N = sp.Poly(D**2*(X*X-V).subs(u,t), w, domain=sp.ZZ)
    offsets = tuple(int(D*(i-7)) for i in labels)
    assert offsets == (-6480,-8640,-5184,-9720,6480)
    assert x*x-N == sp.Poly(-48*D**2*(Q.subs(u,t)-1),w)
    rows = [(x+i)**2-N for i in offsets]
    const, parts = prod(rows).factor_list()
    assert isqrt(const)**2 == const and all(e%2 == 0 for _,e in parts)
    Y = isqrt(const)*prod(g**(e//2) for g,e in parts)
    Z = prod(x+i for i in offsets)
    assert Y**2 == prod(rows)
    factors = [sp.gcd(N,Z+i*Y) for i in (-1,1)]
    assert all(f.degree() == 6 for f in factors) and prod(factors) == N
    assert N.content() == 1
    param = 1717
    n = int(N.eval(param))
    assert gcd(n,2310) == 1 and x.eval(param) == isqrt(n)
    r = isqrt(n)
    entries = [r+i for i in offsets]
    assert gcd(2*prod(entries),n) == 1
    subsets = [1]
    for v in entries:
        subsets += [s*(v*v-n) for s in subsets]
    assert all(s < 0 or isqrt(s)**2 != s for s in subsets[1:-1])
    y = isqrt(subsets[-1])
    assert y*y == subsets[-1]
    got = {gcd(n,prod(entries)+sign*y) for sign in (-1,1)}
    q = 1-R(r*r-n,48*D**2)
    B = 2*(R(r,D)-7)+7*q
    recovered = sp.sqrt(q*(B-q/6)/6)/q
    assert recovered == param and got == {int(f.eval(recovered)) for f in factors}
    assert len(got) == 2 and prod(got) == n
    for v in got:
        assert prime_certificate(v)
    print("offsets", offsets)
    print("w =", param, "N =", n)
    print("certified factors", *sorted(got))
    print("all proper nonempty subsets excluded, both signs and recovery verified")


if __name__ == "__main__":
    q, labels = family()
    elliptic()
    X, V = (u-7)*q/2, (1-7*u)*q-1
    local_checks(q, X, V)
    example(q, labels, X, V)
