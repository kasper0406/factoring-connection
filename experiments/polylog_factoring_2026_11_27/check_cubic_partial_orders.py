"""Exact overorder and power-substitution checks on cyclic Shanks cubics."""
from itertools import combinations, product
from math import gcd

from sympy import primerange

from check_promised_cubic_norms import divide_monic, factor_or_root, fcoeff, multiply
from check_shanks_split_seeds import cubic, roots_from_seed


def sigma(a, t):
    v = [t+2, t, -1]
    square = multiply(v, v, t)
    return [a[0]*(i == 0) + a[1]*v[i] + a[2]*square[i] for i in range(3)]


def crossed(x, y, t, parameter):
    z = [0]*9
    for i in range(3):
        left = x[3*i:3*i+3]
        for j in range(3):
            right = y[3*j:3*j+3]
            for _ in range(i):
                right = sigma(right, t)
            coeff = multiply(left, right, t)
            pos = 3*((i+j) % 3)
            for k, c in enumerate(coeff):
                z[pos+k] += (parameter if i+j >= 3 else 1)*c
    return z


def root_projector(n, t, r):
    q, rem = divide_monic(fcoeff(t), [-r, 1], n)
    assert rem == []
    scale = pow(sum(c*r**i for i, c in enumerate(q)), -1, n)
    return [(c*scale) % n for c in q]


def verify_order(n, t, r, parameter):
    e = root_projector(n, t, r)
    assert [(a-b) % n for a, b in zip(multiply(e, e, t), e)] == [0]*3
    assert all(a % n == 0 for a in multiply(e, sigma(e, t), t))
    # Every row below is stored with common denominator n. The tenth one
    # enlarges the natural integral order by exactly the line e*u^2/n.
    rows = [[n*int(i == j) for i in range(9)] for j in range(9)]
    rows.append([0]*6 + e)
    for x, y in product(rows, repeat=2):
        num = crossed(x, y, t, parameter)
        assert all(z % n == 0 for z in num)
        residual = [(z//n) % n for z in num]
        assert residual[:6] == [0]*6
        coeff = sum(z*r**i for i, z in enumerate(residual[6:])) % n
        assert residual[6:] == [coeff*z % n for z in e]
    outcome = factor_or_root(n, t, e)
    assert outcome == ("root", r) or (outcome[0] == "factor" and n % outcome[1] == 0)


def tables(s):
    result = {}
    for x in range(1, s-1):
        if (x*x+x+1) % s:
            roots = tuple(sorted(roots_from_seed(s, x)))
            result[roots] = True
    return list(result)


def reachable(roots, exponents, s, scale=1, shift=0):
    # Compute every entry of the actual Lagrange evaluation matrices.
    edges = [{i} for i in range(3)]
    for e in exponents:
        for i, x in enumerate(roots):
            v = (scale*pow(x, e, s)+shift) % s
            for j, y in enumerate(roots):
                entry = 1
                for z in roots:
                    if z != y:
                        entry = entry*(v-z)*pow(y-z, -1, s) % s
                if entry:
                    edges[i].add(j)
    for k in range(3):
        for i in range(3):
            if k in edges[i]:
                edges[i] |= edges[k]
    return sum(map(len, edges))


def verify_power_menus():
    total = 0
    for s in primerange(5, 100):
        for roots in tables(s):
            for exponents in ([1], [0], [2], [-1], [s+5], [2, 7], [3, 5],
                              [s-2, s+2], [6, 11, 16]):
                d = gcd(*(e-1 for e in exponents))
                expected = any(pow(r, d, s) == 1 for r in roots)
                assert (reachable(roots, exponents, s) < 9) == expected
                total += 1
    print(f"Power substitutions: {total} local cubic/menu checks, including rank 3 and 9.")


def verify_counts():
    pairs, local_laws = 0, 0
    for p, q in combinations(primerange(5, 90), 2):
        d = gcd(p-1, q-1)
        for s in (p, q):
            valid = [x for x in range(1, s-1) if (x*x+x+1) % s]
            hit = {x for x in valid if pow(x, d, s) == 1}
            triples = sum(roots_from_seed(s, x)[1] in hit for x in hit)
            count = sum(any(y in hit for y in roots_from_seed(s, x)) for x in valid)
            assert count == 3*len(hit)-2*triples
            local_laws += 1
        pairs += 1
    print(f"N-th power: {local_laws} exact seed counts across {pairs} semiprimes.")


def verify_affine():
    pairs = 0
    for s in primerange(5, 70):
        orbits = tables(s)
        for exponent in (2, 7, 12, s+1):
            for scale in (1, 2):
                for shift in (0, -1, 2):
                    bad = sum(3 for roots in orbits
                              if reachable(roots, [exponent], s, scale, shift) < 9)
                    sidon_bound = (1 + (4*s-7)**0.5) / 2
                    fixed = gcd(exponent-1, s-1) if shift == 0 else sidon_bound
                    pair = gcd(exponent+1, s-1) if shift == -1 else sidon_bound
                    assert bad <= 3*(fixed+pair)
                    pairs += 1
    print(f"Affine power substitutions: {pairs} complete local seed distributions.")


if __name__ == "__main__":
    cases = [(115, 6, 78, 115*7159), (377, -1, 7, 377), (323, 0, 225, 323)]
    for args in cases:
        verify_order(*args)
    print(f"Overorders: {100*len(cases)} basis products and {len(cases)} witness extractions.")
    verify_power_menus()
    verify_counts()
    verify_affine()
