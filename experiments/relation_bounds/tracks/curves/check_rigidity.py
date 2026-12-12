"""Small exact checks for fixed-degree recovery. Run with Python 3.10+ and SymPy."""
from math import gcd, isqrt, prod

import sympy as sp

from discover_parabola import lll_rows, short_relation, rational_sqrt

t, X, U, V, Z = sp.symbols("t X U V Z")


def deformation_checks():
    # Keep x's two leading coefficients fixed. Each shared root imposes
    # one determinant constraint after eliminating its velocity.
    x = 100*t**2-25*t-9
    u = 60+400*t-2*x-1
    marks = [sp.Rational(i, 20) for i in (-2, -1, 1, -3)]
    rows = {i: sp.Poly(u+2*i*x+i*i, t) for i in (1, 5, 6, 9, 11)}
    for a, pair in zip(marks, [(5, 6), (6, 9), (9, 11), (1, 5)]):
        assert tuple(i for i, row in rows.items() if not row.eval(a)) == pair
    constraints = sp.Matrix([
        [-u.diff(t).subs(t, a)] + [x.diff(t).subs(t, a)*a**k for k in range(3)]
        for a in marks
    ])
    assert constraints[:3, :].rank() == 3 and constraints.det() == 2400
    print("parabola: rank 3 -> 4 with external mate, determinant 2400")

    # Cubic geometric control. A triple root counts even when its shared
    # partner is simple. The constant square class prevents rational lifts.
    x = -t*(t**2+3)/2
    u = 3*t**2
    rows = {i: sp.factor(u+2*i*x+i*i) for i in (-3, -1, 0, 1, 3)}
    assert sp.expand(prod(rows.values())-3*(3*t*(t**2-1)**2*(t**2+3))**2) == 0
    assert rows[-1] == (t+1)**3 and rows[1] == -(t-1)**3
    assert sp.Poly(sp.resultant(X-x, U-u, t), X, U).total_degree() == 3
    # Build the actual incidence Jacobian, allowing root motions.
    coeff = sp.symbols("a:6")
    dx = coeff[0]+coeff[1]*t
    du = sum(coeff[j+2]*t**j for j in range(4))
    roots = (-1, 1, sp.sqrt(-3), -sp.sqrt(-3))
    motions = sp.symbols("b:4")
    equations = []
    for a, velocity in zip(roots, motions):
        for i in (-3, -1, 1, 3):
            f = rows[i]
            while f.subs(t, a).expand() == 0:
                k = sp.degree(rows[i], t)-sp.degree(f, t)
                equations.append((du+2*i*dx).diff(t, k).subs(t, a)
                                 +f.diff(t).subs(t, a)*velocity)
                f = f.diff(t)
    matrix = sp.Matrix(equations).jacobian(coeff+motions)
    assert matrix.shape == (12, 10) and matrix.rank() == 10
    print("cubic: four full rows, Jacobian rank 10/10, five-row square class 3")


def four_rows():
    # The full-degree subsystem survives after omitting the fifth row.
    center = t*(t*t+3)/2
    N = sp.expand(center**2-3*t*t)
    J = (t**4+6*t*t-3)/4
    A = (center**2-1)*(center**2-9)
    Y = 3*(t*t-1)**2*(t*t+3)
    assert sp.expand(N-t*t*J) == 0
    assert sp.rem(A-Y, t**2, t) == sp.rem(A+Y, J, t) == 0
    for v in range(7, 608, 6):
        x = v*(v*v+3)//2-1
        n = int(N.subs(t, v))
        assert isqrt(n) == x
        offsets = (-2, 0, 2, 4)
        a = prod(x+i for i in offsets)
        assert gcd(2*a, n) == 1
        subsets = [1]
        for i in offsets:
            subsets += [m*((x+i)**2-n) for m in subsets]
        assert all(m < 0 or isqrt(m)**2 != m for m in subsets[1:-1])
        y = isqrt(subsets[-1])
        assert y*y == subsets[-1] and y == Y.subs(t, v)
        assert gcd(a-y, n) == v*v and gcd(a+y, n) == n//(v*v)
        assert gcd(x+1, n) == v
    print("four full rows: 101 minimal unit splits, all exposed by gcd(x+1,N)")


def cubic_model(n):
    """Recover a cubic having quadratic remainder with a distinct double root."""
    x = isqrt(n)
    u = x*x-n
    monomials = (1, X, U, X**2, X*U, U**2, X**3, X**2*U, X*U**2, U**3)
    vals = [int(f.subs({X: x, U: u})) for f in monomials[1:]]
    co = short_relation(vals)
    equation = sum(a*b for a, b in zip(co, monomials))
    slope = sp.Rational(-co[-2], 3*co[-1])
    v = u-slope*x+slope**2/4
    graph = sp.Poly(equation.subs(U, V+slope*X-slope**2/4), X)
    a, b, c = graph.all_coeffs()
    assert a.is_Rational
    center = -b/(2*a)
    disc = sp.Poly(center**2-c/a, V)
    roots = disc.ground_roots()
    odd, = [j for j, k in roots.items() if k == 1]
    even, = [j for j, k in roots.items() if k == 2]
    # (X-center)^2 = lc*(V-odd)*(V-even)^2
    r = 2*(x-center.subs(V, v))/(v-even)
    vp = odd+t**2/(4*disc.LC())
    xp = sp.expand(center.subs(V, vp)+t*(vp-even)/2)
    up = sp.expand(vp+slope*xp-slope**2/4)
    assert equation.subs({X: xp, U: up}).expand() == 0
    assert xp.subs(t, r) == x and up.subs(t, r) == u
    return xp, up, r


def row_mask(coeffs, p, labels):
    """Factor degree <=3 by removing linear factors. Ignore constant units."""
    a = [c % p for c in coeffs]
    while a and not a[0]:
        a.pop(0)
    assert a
    mask = 0
    for j in range(p):
        while len(a) > 1:
            q = [a[0]]
            for b in a[1:]:
                q.append((q[-1]*j+b) % p)
            if q[-1]:
                break
            a = q[:-1]
            mask ^= 1 << j
    if len(a) > 1:
        key = tuple(v*pow(a[0], -1, p) % p for v in a)
        mask ^= 1 << labels.setdefault(key, p+len(labels))
    return mask


def candidates(x, u, p):
    def reduce_row(mask):
        while mask and mask.bit_length() in basis:
            mask ^= basis[mask.bit_length()]
        return mask

    basis, labels = {}, {}
    for i in range(p):
        row = sp.Poly(u+2*i*x+i*i, t, domain=sp.QQ)
        coeffs = [int(c.p)*pow(int(c.q), -1, p) for c in row.all_coeffs()]
        value = reduce_row(row_mask(coeffs, p, labels))
        if value:
            basis[value.bit_length()] = value
    return [s for s in range(p) if not reduce_row(1 << s)]


def interpolate(lists, degree):
    """Impose each evaluation congruence by an index-p kernel step."""
    rows = sp.eye(degree+1).tolist()
    modulus = 1
    for p, values in lists.items():
        modulus *= p
        for s in values:
            col = [pow(s, j, p) for j in range(degree+1)]
            y = [int(sum(a*b for a, b in zip(r, col))) % p for r in rows]
            if not any(y):
                continue
            j = next(k for k, v in enumerate(y) if v)
            for k, v in enumerate(y):
                if k != j and v:
                    m = v*pow(y[j], -1, p) % p
                    rows[k] = [a-m*b for a, b in zip(rows[k], rows[j])]
            rows[j] = [p*a for a in rows[j]]
    coeff = lll_rows([list(map(int, row)) for row in rows])[0]
    f = sp.Poly(sum(c*t**j for j, c in enumerate(coeff)), t)
    assert all(f.eval(a) % p == 0 for p, values in lists.items() for a in values)
    return list(f.ground_roots()), sum(abs(c) for c in coeff), modulus


def cubic_control():
    # This two-row fixture tests the decoder after small height is given.
    # It does not instantiate the five-row arithmetic promise.
    w = 10**18
    v = 7+w*w
    x = (v*(v-2)**2-v*w*w-3)//2
    n = (x+1)**2-v*w*w
    assert isqrt(n) == x and gcd(2*(x+1)*(x+2), n) == 1
    xp, up, r = cubic_model(n)
    M = sp.expand(xp**2-up)
    assert sp.Poly(M, t).is_irreducible
    assert r == v-sp.Rational(7, 2)
    lists = {}
    disc = sp.discriminant(M, t).as_numer_denom()[0]
    for p in sp.primerange(5, 101):
        if disc % p:
            lists[p] = candidates(xp, up, p)
    # Check the modular search independently by enumerating every support.
    for p in sorted(lists)[:3]:
        masks = []
        ids = {}
        for i in range(p):
            row = sp.Poly(up+2*i*xp+i*i, t).clear_denoms()[1]
            fs = sp.Poly(row, t, modulus=p).factor_list()[1]
            masks.append(sum(1 << ids.setdefault(tuple(g.monic().all_coeffs()), len(ids))
                             for g, k in fs if k % 2))
        span = {0}
        for mask in masks:
            span |= {a ^ mask for a in span}
        keys = [tuple(sp.Poly(t-i, t, modulus=p).all_coeffs()) for i in range(p)]
        assert lists[p] == [i for i, key in enumerate(keys)
                            if key in ids and (1 << ids[key]) in span]
    degree = 2*max(map(len, lists.values()))+1
    roots, norm, modulus = interpolate(lists, degree)
    assert norm*7**degree < modulus
    recovered = {}
    # Only the square-twist case is implemented. Try the entire root list.
    for s in roots:
        lifted = sp.Poly(M.subs(t, s+Z**2), Z).factor_list()[1]
        if len(lifted) != 2:
            continue
        f = lifted[0][0].monic().as_expr()
        g = sp.Poly(xp, t).LC()*(f+f.subs(Z, -Z))/2
        even = sp.Poly(g, Z)
        assert all(k % 2 == 0 for (k,), _ in even.terms())
        G = sum(a*(r-s)**(k//2) for (k,), a in even.terms())
        R = rational_sqrt(G**2-n)
        if R is None:
            continue
        got = {gcd(int((G+i*R).as_numer_denom()[0]), n) for i in (-1, 1)}
        if min(got) > 1 and max(got) < n:
            recovered[s] = got
    s = sp.Rational(7, 2)
    assert set(roots) == {-s, s} and set(recovered) == {s}
    assert all(7*pow(2, -1, p) % p in ls for p, ls in lists.items())
    print(f"cubic: {n.bit_length()} bits, {len(lists)} primes, "
          f"list sizes {sorted(set(map(len, lists.values())))}, "
          f"roots {sorted(roots)}, verified {s}")
    got = recovered[s]
    A, B = (x+1)*(x+2), w*v*(v-2)
    assert B**2 == prod((x+i)**2-n for i in (1, 2))
    assert got == {gcd(A+i*B, n) for i in (-1, 1)}
    assert len(got) == 2 and prod(got) == n and min(got) > 1
    print("two-row control: irreducible sextic, both proper sign gcds reproduced")


if __name__ == "__main__":
    deformation_checks()
    four_rows()
    cubic_control()
