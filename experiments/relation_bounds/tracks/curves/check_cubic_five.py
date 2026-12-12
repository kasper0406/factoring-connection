"""Exact checks for the five-row cubic family and a decoder on one large input."""
from math import gcd, isqrt, prod

import sympy as sp

from check_discovery import prime_certificate
from check_rigidity import candidates, interpolate, t, X, U, Z
from discover_parabola import short_relation

r, w, s, j = sp.symbols("r w s j")
labels = (0, 1-r, r-1, r*(1-r), -r)
x = (r**2*(s**3-5*s**2+7*s-2)+(r-1)*(s-1))/2
u = r**2*(r-1)*(2-s)
M = sp.expand(x**2-u)
G = (r**2*(w**6-3*w**4+3*w**2-2)+(r-1)*(w**2+1))/2
D = r**2*w*(w**2-1)*(w**2-2)+(r-1)*w


def star():
    center = 16*w**6-189*w**2-81
    poly = center**2-61236*w**2
    assert sp.expand((center+162)**2-poly-(72*w**3)**2) == 0
    a = int(center.subs(w, 160))-1
    N = int(poly.subs(w, 160))
    offsets = (1, -485, 190, 379, -566)
    A = prod(a+i for i in offsets)
    assert isqrt(N) == a and gcd(2*A, N) == 1
    subsets = [1]
    for i in offsets:
        subsets += [m*((a+i)**2-N) for m in subsets]
    assert all(m < 0 or isqrt(m)**2 != m for m in subsets[1:-1])
    y = isqrt(subsets[-1])
    assert y*y == subsets[-1]
    factors = {gcd(A+sign*y, N) for sign in (-1, 1)}
    assert factors == {268435156249681, 268435746073681}
    assert prod(factors) == N and all(prime_certificate(p) for p in factors)
    assert {a+163+sign*72*160**3 for sign in (-1, 1)} == factors
    print(f"unpaired linear row: certified {N}, singleton offset 163")


def identities():
    a, b = r*s-3*r+1, r*s-2*r-1
    c, d = r*s-2*r+1, r*s-r-1
    rows = (
        -r**2*(r-1)*(s-2),
        -(r-1)*(s-2)*c*d,
        s*(r-1)*a*b,
        -r*(r-1)*(s-1)*a*d,
        -r*(s-1)*b*c,
    )
    for i, row in zip(labels, rows):
        assert sp.expand(u+2*i*x+i*i-row) == 0
    Y = r**2*w*(r-1)**2*(s-1)*(s-2)*a*b*c*d
    assert sp.expand(prod(rows)-Y**2).subs(s, w**2).expand() == 0
    assert sp.expand(M.subs(s, w**2)-(G-D)*(G+D)) == 0
    A = prod(x+i for i in labels)
    for sign in (-1, 1):
        q, rem = sp.div((A+sign*Y).subs(s, w**2), G+sign*D,
                        w, domain=sp.QQ.frac_field(r))
        assert not rem and sp.denom(sp.together(q)) == 16
    # Reduction modulo 11 certifies irreducibility for all r = 5 mod 11.
    f = sp.Poly((4*M).expand().subs(r, 5), s, modulus=11)
    assert f.degree() == 6 and f.is_irreducible
    print("symbolic rows, both sign quotients and irreducibility mod 11 verified")


def split_residues():
    row = ((u+2*j*x+j**2).subs(r, 5)).expand()
    disc = sp.Poly(sp.discriminant(row, s), j)
    # A denominator divisible by 29 leaves the nonsquare leading term.
    assert disc.degree() == 6 and pow(int(disc.LC()), 14, 29) == 28
    assert disc.eval(0) == 0
    assert all(int(disc.nth(1) if i == 0 else disc.eval(i)) % 29
               for i in range(29))
    neighbors = {}
    for i in range(1, 29):
        roots = [z for z in range(29) if int(row.subs({j: i, s: z})) % 29 == 0]
        if len(roots) == 3:
            neighbors[i] = sorted(100*(2-z)*pow(i, -1, 29) % 29 for z in roots)
    assert neighbors == {
        2: [1, 22, 27], 4: [9, 21, 24], 9: [4, 24, 25],
        15: [7, 20, 28], 21: [4, 11, 16], 24: [4, 9, 25], 25: [0, 9, 24],
    }
    assert sp.factor(row.subs(s, 0)) == (j-50)*(j-4)
    print("mod 29 split labels and required neighbors", neighbors)


def sample(n, parameter=5):
    val = {r: parameter, s: 4*n*n}
    a, b = int(x.subs(val)), int(u.subs(val))
    return a, b, tuple(int(sp.sympify(i).subs(r, parameter)) for i in labels)


def check(n, parameter=5):
    a, b, offsets = sample(n, parameter)
    N = a*a-b
    assert isqrt(N) == a
    A = prod(a+i for i in offsets)
    assert gcd(2*A, N) == 1
    subs = [1]
    for i in offsets:
        subs += [m*((a+i)**2-N) for m in subs]
    assert all(m < 0 or isqrt(m)**2 != m for m in subs[1:-1])
    y = isqrt(subs[-1])
    assert y*y == subs[-1]
    factors = tuple(gcd(A+sign*y, N) for sign in (-1, 1))
    assert factors == tuple(int((G+sign*D).subs({w: 2*n, r: parameter}))
                            for sign in (-1, 1))
    assert min(factors) > 1 and prod(factors) == N
    return N, factors


def window(n):
    N, factors = check(n)
    assert all(prime_certificate(p) for p in factors)
    a = isqrt(N)
    pivots, dependencies = {}, []
    for i in range(-20, 21):
        assert gcd(a+i, N) == 1
        value = (a+i)**2-N
        pieces = sp.factorint(value)
        assert prod(p**e for p, e in pieces.items()) == value
        support = {p for p, e in pieces.items() if e % 2}
        used = {i}
        while support and max(support) in pivots:
            v, mask = pivots[max(support)]
            support, used = support ^ v, used ^ mask
        if support:
            pivots[max(support)] = (support, used)
        else:
            dependencies.append(sorted(used))
    assert dependencies == [[-20, -5, -4, 0, 4]] and len(pivots) == 40
    print(f"n={n} certified {N} = {factors[0]} * {factors[1]}, 41 units, rank 40")


def decode(N):
    """Only N enters. Try cubic graphs x(U) and twists +1,-1."""
    a = isqrt(N)
    b = a*a-N
    mon = (1, X, U, X**2, X*U, U**2, X**3, X**2*U, X*U**2, U**3)
    co = short_relation([int(f.subs({X: a, U: b})) for f in mon[1:]])
    equation = sum(c*f for c, f in zip(co, mon))
    xp, = sp.solve(equation.subs(U, t), X)
    assert xp.subs(t, b) == a and sp.degree(xp, t) == 3
    poly = sp.expand(xp*xp-t)
    disc = sp.discriminant(poly, t).as_numer_denom()[0]
    lists = {p: candidates(xp, t, p) for p in sp.primerange(7, 160) if disc % p}
    degree = 2*max(map(len, lists.values()))+1
    roots, norm, modulus = interpolate(lists, degree)
    output = {}
    for z in roots:
        for sign in (-1, 1):
            q = sign*(b-z)
            if not q.is_Integer or q < 0 or isqrt(q)**2 != q:
                continue
            lift = sp.Poly(poly.subs(t, z+sign*Z**2), Z)
            for f, _ in lift.factor_list()[1]:
                if f.degree() == 6:
                    value = f.monic().eval(isqrt(q))
                    g = gcd(int(value.as_numer_denom()[0]), N)
                    if 1 < g < N:
                        output.setdefault((z, sign), set()).add(g)
    print(f"{N.bit_length()} bits, {len(lists)} primes, roots {sorted(roots)}, "
          f"successful (root, twist) {sorted(output)}")
    assert norm*200**degree < modulus and set(roots) == {0, 200}
    return output


if __name__ == "__main__":
    star()
    identities()
    split_residues()
    window(6)
    window(9)
    # Second curve in the congruence class. Use an actual unit specialization.
    for n in range(1000, 1200):
        a, b, offsets = sample(n, 5+133980)
        if gcd(2*prod(a+i for i in offsets), a*a-b) == 1:
            check(n, 5+133980)
            print(f"r=133985 n={n} minimal unit split")
            break
    else:
        raise AssertionError("no second sample")
    number, expected = check(3*10**21)
    assert decode(number) == {(200, -1): set(expected)}
