"""Eliminate the five connected incidence types over Q. See connected-nodes.md."""
from itertools import combinations, permutations, product
from math import prod

import sympy as sp

k, l, m, t = sp.symbols("k l m t")
P, N, K, L, M = range(5)  # labels +1, -1, k, l, m
# Edges outside the double node edge, followed by the unmatched vertex.
PATTERNS = {
    "fork": ([(P, K), (K, L), (K, M)], N),
    "chain": ([(P, K), (K, L), (N, M)], K),
    "tail": ([(P, K), (N, K), (K, L), (L, M)], L),
    "cross": ([(P, K), (N, L), (K, L), (K, M)], L),
    "triangle": ([(P, K), (N, L), (K, L), (K, M), (L, M)], M),
}


def canonical(edges, odd):
    return min((tuple(sorted(tuple(sorted((perm[i], perm[j]))) for i, j in edges)),
                perm[odd]) for left in permutations((P, N))
               for right in permutations((K, L, M)) for perm in [left+right])


def incidence_check():
    possible = list(combinations(range(5), 2))[1:]
    types = set()
    for bits in product((0, 1), repeat=len(possible)):
        edges = [e for e, v in zip(possible, bits) if v]
        reached = {P, N}
        for _ in range(3):
            for i, j in edges:
                if i in reached or j in reached:
                    reached.update((i, j))
        if len(reached) < 5:
            continue
        for odd in range(5):
            counts = [sum(i in e for e in edges)+(i == odd) for i in range(5)]
            if counts[:2] == [1, 1] and all(c in (1, 3) for c in counts[2:]):
                types.add(canonical(edges, odd))
    assert len(types) == 5 and types == {canonical(*p) for p in PATTERNS.values()}


def numerator(expr):
    return sp.cancel(expr).as_numer_denom()[0]


def mark(i, j):
    return -(i+j)/(1+i*j)


def hit(q, i, j):
    return sp.cancel(q.subs(t, mark(i, j))-1-i*j)


def tangent(q, i, j):
    a, b, c = sp.Poly(q, t).all_coeffs()
    B, C = sp.cancel(b/a), sp.cancel(c/a)
    u = mark(i, j)
    value = sp.cancel((B-1/i)**2-4*C-2*(B+1/i)*u-3*u*u)
    # Independent check by actual division at two exact specialisations.
    for coords in [(2, 3, 5), (7, -2, 4)]:
        at = dict(zip((k, l, m), coords))
        row = ((1+i*t)*q+i*i-1).subs(at)
        quotient, remainder = sp.div(row, t-u.subs(at), t)
        assert remainder == row.subs(t, u.subs(at))
        assert sp.discriminant(sp.Poly(quotient, t).monic()) == value.subs(at)
    return value


def systems():
    # The row R_k has three specified roots. Its value at -1/k fixes the scale.
    f = sp.cancel(prod(t-mark(k, i) for i in (1, l, m)))
    q = sp.cancel((k*k-1)*(f/f.subs(t, -1/k)-1)/(1+k*t))
    assert sp.degree(q, t) == 2
    u = numerator(tangent(q, l, k))
    v = u.xreplace({l: m, m: l})
    assert sp.cancel(tangent(q, m, k)-tangent(q, l, k).xreplace({l: m, m: l})) == 0
    yield "fork", u, sp.exquo(u-v, l-m, l, m, k)
    meet = numerator(hit(q, -1, l))
    yield "cross", meet, v
    yield "triangle", meet, numerator(hit(q, l, m)/((k-l)*(k-m)))

    # R_k meets both node rows and l.
    a = -k*k*(1+k*l)/(k*k-1)
    q = a*(t*t-1)-k*t+1
    assert hit(q, k, l) == 0
    yield "tail", numerator(hit(q, l, m)/(k-m)), numerator(tangent(q, m, l))

    # Interpolate through the three prescribed edges.
    a = -(k*l+1)*(2*k*k*l+k*k+k*m+k-m)/(2*(k*k-1)*(l+1))
    q = a*(t*t-1)-(k+m)*t/2+1+(k-m)/2
    assert hit(q, 1, k) == hit(q, -1, m) == hit(q, k, l) == 0
    yield "chain", numerator(tangent(q, l, k)), numerator(tangent(q, m, -1))


def triangle(f):
    a, b, S, T = sp.symbols("a b S T")
    rev = sp.cancel(f.subs({k: 1/a, l: -1/b})*a**4*b**4)
    poly = -S**4+3*S**3-3*S**2-2*S+4+(3*S**2-6*S+4)*T
    assert sp.expand(rev-poly.subs({S: a+b, T: a*b})) == 0
    t0 = sp.solve(poly, T)[0]
    assert sp.cancel(S*S-4*t0-(S-2)**2*(5-(S-1)**2)/(3*(S-1)**2+1)) == 0
    assert sum((y*y-x*(x+1)*(x+16)) % 7 == 0
               for x, y in product(range(7), repeat=2)) == 7
    squares = {i*i % 16 for i in range(16)}
    assert all((3*i**4-34*i*i*j*j+75*j**4) % 16 not in squares
               for i, j in product(range(16), repeat=2) if i % 2 or j % 2)
    print("triangle: symmetric quartic and descent residues verified")


def eliminate(name, f, g):
    # These factors can never vanish for three distinct nonzero extra labels.
    units = (k, l, k-1, k+1, l-1, l+1, k-l)
    def trivial(poly):
        return any(sp.cancel(poly/u).is_number for u in units)

    first = sp.Poly(f, m)
    assert first.degree() >= 1
    assert all(trivial(h) for h, _ in sp.factor_list(first.LC())[1])
    res = sp.resultant(f, g, m)
    for i, j in [(2, 3), (3, 7), (-5, 6)]:
        at = {k: i, l: j}
        assert res.subs(at) == sp.resultant(f.subs(at), g.subs(at), m)
    parts = [h for h, _ in sp.factor_list(res)[1] if not trivial(h)]
    assert len(parts) == 1
    h, = parts
    if name == "triangle":
        triangle(h)
        return
    y, x = (k, l) if name in ("fork", "chain") else (l, k)
    degree = sp.degree(h, y)
    disc = sp.Poly(sp.discriminant(h, y), x)
    odd = sum(p.degree() for p, power in disc.sqf_list()[1] if power % 2)
    odd += disc.degree() % 2
    assert odd > 2*degree
    print(f"{name}: degree {degree}, odd places {odd}, genus >= {1+odd//2-degree}")


if __name__ == "__main__":
    incidence_check()
    for entry in systems():
        eliminate(*entry)
