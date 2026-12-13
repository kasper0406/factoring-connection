"""Exact conic candidates and independent overlap controls. Run with assertions."""
from itertools import permutations, combinations
from math import gcd, isqrt, lcm, prod

import sympy as sp

z, t = sp.symbols("z t")


def roots(expr):
    poly = sp.Poly(expr, z, domain=sp.QQ)
    assert not poly.is_zero
    return [r for r in poly.ground_roots() if 0 <= r <= 1]


def square(r):
    return r >= 0 and isqrt(int(r.p))**2 == r.p and isqrt(int(r.q))**2 == r.q


def candidates(anchors):
    """Return rational polynomial candidates before the lattice/bucket test."""
    out = set()

    def add(shift, missing, H, K, s, size):
        u = shift+missing
        if not (u.is_Integer and u > 0 and u not in anchors and K > 0):
            return
        labels = [v-shift for v in (*anchors, u)]
        if min(labels) <= 0:
            return
        # Independent test of the product and every proper subproduct.
        X = (t*t-H*t-K*s)/(2*K)
        rows = [t+2*v*X+v*v for v in labels]
        def polynomial_square(r):
            unit, factors = sp.factor_list(r, t)
            return square(sp.Rational(unit)) and all(e % 2 == 0 for _, e in factors)
        if not polynomial_square(prod(rows)):
            return
        if any(polynomial_square(prod(q)) for n in (1, 2) for q in combinations(rows, n)):
            return
        out.add((int(u), size, shift, H, K, s))

    for A, B, C, D in permutations(anchors):
        a, b, c, d = [v-z for v in (A, B, C, D)]
        if A < D:
            # The four known labels are a consecutive path in a pentagon.
            H = (b*b*(a+c)-c*c*(b+d))/(b-c)
            K = H*b-b*b*(a+c)
            for shift in roots((H*a-K-b*a*a)*d*d-(H*d-K-c*d*d)*a*a):
                aa, bb, hh, kk = [v.subs(z, shift) for v in (a, b, H, K)]
                if aa and kk:
                    s = aa+bb+(aa**2*bb**2-hh*aa*bb)/kk
                    add(shift, (hh*aa-kk)/aa**2-bb, hh, kk, s, 5)

        if A == min(anchors) and B < D:
            # The new row is tangent.
            for shift in roots(a*c*(b+d)-b*d*(a+c)):
                aa, bb, cc, dd = [v.subs(z, shift) for v in (a, b, c, d)]
                s = aa*cc/(aa+cc)
                h = (aa+cc)*(bb+dd)
                for v in sp.Poly((s-t)*(h*(s-t)+4*s*t**2), t).ground_roots():
                    add(shift, v, h, s*h, s, 4)

        if A < C:
            # A,B,C are a path, D is the tangent row.
            P, f = a+c, d
            first = f*P-a*c
            second = b**2*P**2*first-4*a*c*f**2*(b*P-a*c)
            for shift in set(roots(first)+roots(second)):
                aa, bb, cc = [v.subs(z, shift) for v in (a, b, c)]
                s = aa*cc/(aa+cc)
                if bb > s:
                    v = s*bb/(bb-s)
                    h = (aa+cc)*(bb+v)
                    add(shift, v, h, s*h, s, 4)
    return sorted(out)


def soluble(A, B, C, p, exponent):
    """Does A*n^2+B*n+C vanish modulo p^exponent?"""
    while exponent and A % p == B % p == C % p == 0:
        A, B, C = A//p, B//p, C//p
        exponent -= 1
    if not exponent:
        return True
    if p == 2:
        rs = [r for r in range(2) if (A*r*r+B*r+C) % 2 == 0]
    elif A % p:
        rs = [int((v-B)*pow(2*A, -1, p) % p)
              for v in sp.sqrt_mod(B*B-4*A*C, p, all_roots=True)]
    elif B % p:
        return True  # simple linear root lifts
    else:
        return False
    for r in rs:
        slope = 2*A*r+B
        if exponent == 1 or slope % p:
            return True
        if soluble(p*A, slope, (A*r*r+B*r+C)//p, p, exponent-1):
            return True
    return False


def integral(candidate):
    _, _, shift, H, K, s = candidate
    p, q = int(shift.p), int(shift.q)
    e = gcd(2, q)
    modulus = q//e
    inv = pow(2*p//e, -1, modulus)
    T = shift**2+sp.Rational(e, q)*t
    x = (T*T-H*T-K*s)/(2*K)-shift
    coeff = sp.Poly((x-inv*t)/modulus, t, domain=sp.QQ).all_coeffs()
    L = lcm(*(int(v.q) for v in coeff))
    abc = [int(L*v) for v in coeff]
    return all(soluble(*abc, int(prime), power) for prime, power in sp.factorint(L).items())


def check_local():
    count = 0
    for p in (2, 3, 5, 7):
        for power in range(1, 5):
            m = p**power
            for A in range(-2, 4):
                for B in range(-2, 4):
                    for C in range(-2, 4):
                        brute = any((A*n*n+B*n+C) % m == 0 for n in range(m))
                        assert soluble(A, B, C, p, power) == brute
                        count += 1
    print("local quadratic tests", count)


def check_example():
    w = sp.Symbol("w")
    x = 4*w*w+169*w-90
    n = x*x+60840*w
    left, right = w*w+52*w+36, 16*w*w+520*w+225
    assert sp.expand(n-left*right) == 0
    base = (780, 2340, 234, 195)
    rows = {i: (x+i)**2-n for i in (*base, 180, 3380)}
    assert sp.expand(rows[180]-1440*w*w) == 0
    assert sp.expand(rows[3380]-27040*(w+20)**2) == 0
    nn = int(n.subs(w, 7801))
    assert isqrt(nn) == x.subs(w, 7801)
    assert all(sp.isprime(f.subs(w, 7801)) for f in (left, right))
    for labels in ((*base, 180), (*base, 3380), (180, 3380)):
        A = prod(x+i for i in labels)
        c, fac = sp.factor_list(prod(rows[i] for i in labels), w)
        B = isqrt(int(c))*prod(p**(e//2) for p, e in fac)
        assert sp.expand(B**2-prod(rows[i] for i in labels)) == 0
        if labels[-1] == 180:
            assert sp.rem(A+B, n, w, domain=sp.QQ) == 0
        else:
            minus, plus = (left, right) if len(labels) == 2 else (right, left)
            assert sp.rem(A-B, minus, w, domain=sp.QQ) == 0
            assert sp.rem(A+B, plus, w, domain=sp.QQ) == 0
        assert gcd(int(2*A.subs(w, 7801)), nn) == 1
        vals = [int(rows[i].subs(w, 7801)) for i in labels]
        assert all(isqrt(prod(q))**2 != prod(q)
                   for l in range(1, len(vals)) for q in combinations(vals, l))
        print("w=7801", nn, labels, "gcd", gcd(int((A-B).subs(w, 7801)), nn))
    resultant = sp.resultant(n, 2*prod(x+i for i in rows), w)
    assert set(sp.factorint(abs(resultant))) == {2, 3, 5, 13, 151}


def overlap_controls():
    # The base support is fixed. Test all short alternative completions
    # against the full prime support bound, including label collisions.
    base = (780, 2340, 234, 195)
    u, v = 3380, 180
    delta = 2*prod(abs(a-b) for a, b in combinations((*base, u), 2))
    for w in range(7700, 7801):
        x = 4*w*w+169*w-90
        n = x*x+60840*w
        R = lambda j: (x+j)**2-n
        d = prod(p for p, e in sp.factorint(R(u)).items() if e % 2)
        assert d == 10 and delta*(v-u)*prod(v-a for a in base) % d == 0
        y = isqrt(R(u)*R(v))
        M = (x+u)*(x+v)-n
        assert M*M-y*y == n*(u-v)**2 and 0 < M-y < M+y < n
        if gcd(n, 2*(x+u)*(x+v)) == 1:
            assert 1 < gcd(n, M-y) < n
    print("two-row identity checked at 101 parameters")


if __name__ == "__main__":
    tests = {
        (1, 2, 3, 4): [],
        (75, 80, 96, 120): [(150, 5, 0)],
        (76, 81, 97, 121): [(151, 5, 1)],
        (195, 234, 780, 2340): [(180, 4, 0), (3380, 4, 0)],
        (180, 195, 234, 780): [(2340, 4, 0)],
        (195, 234, 780, 3380): [(2340, 4, 0)],
    }
    for anchors, expected in tests.items():
        records = candidates(anchors)
        options = [o[:3] for o in records]
        assert all(integral(o) for o in records)
        assert options == expected
        print("anchors", anchors, "candidates (offset, cycle size, shift)", options)
    check_local()
    check_example()
    overlap_controls()
