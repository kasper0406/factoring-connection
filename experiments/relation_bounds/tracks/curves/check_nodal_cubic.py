"""Exact checks for the sharp affine-square-root obstruction. Python 3.10+ and SymPy."""
from math import gcd, isqrt, prod

import sympy as sp

from check_discovery import prime_certificate

t, w, z, j = sp.symbols("t w z j")
R = sp.Rational
scale = 249263459866898750
example = 200000005887


def verify_family():
    # The two tangents share their remaining root. The third cubic through
    # their companion rows has roots -1, 1, h.
    l = 24*z/(9*z**2+16)
    m = -8*z/(z**2+16)
    a = sp.factor(16*l*l*m*m*(1+l*m)/(l-m)**2)
    k = sp.factor(-a*(l+m)*(3*l*m+1)/(2*l*m*(l*m+1)))
    q = a*(t*t-1)-k*t+1
    h = sp.cancel((k*k-a)/(a*k))
    shared = sp.cancel(-(l+m)/(1+l*m))

    def row(i):
        return (1+i*t)*q+i*i-1

    assert sp.cancel(16*l*l*m*m+9*(l+m)**2+12*l*m) == 0
    assert sp.cancel(row(k)-a*k*(t*t-1)*(t-h)) == 0
    assert sp.cancel(row(l)-a*l*(t-shared)*(t+z/4)**2) == 0
    assert sp.cancel(row(m)-a*m*(t-shared)*(t-4/(3*z))**2) == 0
    vals = tuple(v.subs(z, 2) for v in (a, k, l, m, h, shared))
    assert vals == (R(2448, 3185), -R(948, 3185), R(12, 13), -R(4, 5),
                    R(3992, 1343), -R(8, 17))
    print("symbolic tangencies and the five-row pattern verified")
    return vals


def mod(value, p):
    b, c = sp.Rational(value).as_numer_denom()
    return int(b)*pow(int(c), -1, p) % p


def reduce_poly(f, x, p):
    terms = sp.Poly(f, x, domain=sp.QQ).all_coeffs()
    return sp.Poly.from_list([mod(c, p) for c in terms], x, modulus=p)


def local_checks(q, a, l, m, h):
    # The same congruences hold for every admissible z congruent to 2.
    delta = q.subs(t, h)/a
    assert delta == R(9245521, 898704)
    assert pow(mod(delta, 29), 14, 29) == 28
    base = t*t*q*q/4-q+1
    sextic = reduce_poly(base, t, 29)
    assert sextic.degree() == 6 and sextic.is_irreducible
    print("mod 29: nonsquare node invariant and irreducible sextic")

    p = 131
    qbar = reduce_poly(q, t, p)
    assert qbar.is_irreducible and (qbar-1).is_irreducible
    disc = sp.discriminant((1+j*t)*q+j*j-1, t)
    rest = reduce_poly(sp.cancel(disc/((j-l)*(j-m))), j, p)
    assert rest.degree() == 4 and not rest.ground_roots()
    assert pow(mod(-27*a*a, p), (p-1)//2, p) == p-1
    vals = [int(qbar.eval(i)) % p for i in range(p)]
    graph = {}
    for i in range(1, p):
        f = qbar*(1+i*sp.Poly(t, t, modulus=p))+(i*i-1)
        roots = f.ground_roots()
        if sum(roots.values()) == 3:
            graph[i] = [(int(y) % p, (-int(y)*vals[int(y) % p]-i) % p)
                        for y in roots]
    sizes = [len(graph)]
    while graph:
        graph = {i: edges for i, edges in graph.items()
                 if all(y == mod(h, p) or b in graph for y, b in edges)}
        assert len(graph) < sizes[-1]
        sizes.append(len(graph))
    assert sizes == [20, 4, 0]
    print("mod 131: outside split-label counts", sizes)


def integral_model(q, k, l, m, h):
    d = -R(1, 87295)
    twist = -sp.Poly(q, t).LC()*k*l*m*d
    assert sp.sqrt(twist).is_Rational
    T = h+d*w*w
    C = sp.Poly((-scale*t*q/2).subs(t, T), w, domain=sp.ZZ)
    V = sp.Poly((scale**2*(q-1)).subs(t, T), w, domain=sp.ZZ)
    offsets = tuple(1-scale*i for i in (-1, 1, k, l, m))
    assert all(sp.sympify(i).is_Integer for i in offsets)
    offsets = tuple(map(int, offsets))
    M = C*C-V
    assert M.content() == 1
    factors = M.factor_list()[1]
    assert len(factors) == 2 and all(e == 1 and f.degree() == 6 for f, e in factors)
    x = C-1
    rows = [(x+i)**2-M for i in offsets]
    const, pieces = prod(rows).factor_list()
    assert isqrt(const)**2 == const and all(e % 2 == 0 for _, e in pieces)
    Y = isqrt(const)*prod(g**(e//2) for g, e in pieces)
    A = prod(x+i for i in offsets)
    assert Y*Y == prod(rows)
    assert {sp.gcd(A+i*Y, M) for i in (-1, 1)} == {f for f, _ in factors}
    print("integer coordinates, both polynomial sign gcds and sextic factors verified")
    return M, offsets, [f for f, _ in factors]


def recover(N, h, factors):
    # One square root of the product of two affine expressions in x,U.
    x = isqrt(N)
    U = x*x-N
    Q = 1+R(U+2*x+1, scale**2)
    TQ = -R(2*(x+1), scale)
    rad = sp.cancel(87295*Q*(h*Q-TQ))
    root = sp.sqrt(rad)
    assert root.is_Rational and Q != 0
    recovered = abs(root/Q)
    assert recovered.is_Integer
    return int(recovered), {int(f.eval(recovered)) for f in factors}


def certify(p):
    # Hints for the top level only. Verify each prime recursively and
    # the complete factorisation of p-1 before the Lucas order check.
    hints = (3413, 19079460203, 187405836711307544989,
             3146630981992001356779000709000627, 196711871876176103,
             399544807910924141926476993338710908966158167)
    remaining = p-1
    divisors = []
    for q in (2, 3, 5, 61, 83, 193, *hints):
        if remaining % q == 0:
            assert prime_certificate(q)
            divisors.append(q)
            while remaining % q == 0:
                remaining //= q
    assert remaining == 1
    assert any(pow(a, p-1, p) == 1 and
               all(gcd(pow(a, (p-1)//q, p)-1, p) == 1 for q in divisors)
               for a in range(2, 1000))


def main():
    a, k, l, m, h, _ = verify_family()
    q = a*(t*t-1)-k*t+1
    local_checks(q, a, l, m, h)
    poly, offsets, factors = integral_model(q, k, l, m, h)
    N = int(poly.eval(example))
    x = isqrt(N)
    assert N.bit_length() == 465
    assert x+1 == 144*example**6-116963340*example**4+31943158404625*example**2-2929272906161407000
    A = prod(x+i for i in offsets)
    assert gcd(2*A, N) == 1
    subsets = [1]
    for i in offsets:
        subsets += [v*((x+i)**2-N) for v in subsets]
    assert all(v < 0 or isqrt(v)**2 != v for v in subsets[1:-1])
    y = isqrt(subsets[-1])
    assert y*y == subsets[-1]
    got = {gcd(N, A+i*y) for i in (-1, 1)}
    assert len(got) == 2 and prod(got) == N and min(got) > 1
    assert recover(N, h, factors) == (example, got)
    for p in sorted(got):
        certify(p)
    print("offsets", offsets)
    print("465-bit N", N)
    print("certified factors", *sorted(got))
    print("30 proper nonempty subsets excluded, quadratic recovery verified")


if __name__ == "__main__":
    main()
