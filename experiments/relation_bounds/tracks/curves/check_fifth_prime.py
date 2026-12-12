"""Exact controls for fifth-prime.md. The projection is a relaxation."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod

from sympy import primerange
from sympy.ntheory.modular import crt


def box(d):
    assert d % 20 == 0
    return [list(primerange(i*d//20, (i+1)*d//20)) for i in range(10, 14)]


def bilinear(groups, qs, k, shift):
    """Use residue histograms and exact variances instead of complex characters."""
    count = 0
    main = error = va = vb = Fraction(0)
    for q in qs:
        assert gcd(q, k*shift) == 1
        a, b = [Counter(u*v % q for u, v in product(*s) if (u*v) % q)
                for s in (groups[:2], groups[2:])]
        target = shift*pow(k, -1, q) % q
        hits = sum(v*b[target*pow(u, -1, q) % q] for u, v in a.items())
        ca, cb = sum(a.values()), sum(b.values())
        avg = Fraction(ca*cb, q-1)
        main += avg
        count += hits
        error += abs(hits-avg)
        va += sum(z*z for z in a.values())-Fraction(ca*ca, q-1)
        vb += sum(z*z for z in b.values())-Fraction(cb*cb, q-1)
    assert abs(count-main) <= error and error**2 <= va*vb
    return count


def projection(d):
    groups = box(d)
    qs = list(primerange(d, 2*d))
    b = d**4
    projected = simultaneous = 0
    for ps in product(*groups):
        r = prod(ps)
        # One x in the half-open interval of length r.
        residues = [-(j+1)*pow(2, -1, p) % p for j, p in enumerate(ps, 2)]
        base, step = map(int, crt(ps, residues))
        assert step == r
        x = b+2+(base-b-2) % r
        n = (x+1)**2-r
        assert b*b <= n < 2*b*b and isqrt(n) == x
        rows = [(x+j)**2-n for j in range(1, 6)]
        assert rows[0] == r
        assert all(gcd(r, row) == p for row, p in zip(rows[1:], ps))
        common = gcd(rows[1], rows[2])
        for q in qs:
            shifted = (r-2) % q == 0
            both = shifted and (2*x+5) % q == 0
            assert both == (common % q == 0)
            projected += shifted
            simultaneous += both
    assert projected == bilinear(groups, qs, 1, 2)
    assert 0 < simultaneous < projected
    print("D, tuples, projected pairs, simultaneous pairs",
          d, prod(map(len, groups)), projected, simultaneous)


def overlap():
    # Allow q among the factors and check exclusion of the zero residue.
    groups = [list(primerange(17, 44))]*4
    qs = list(primerange(19, 53))
    for k, shift in [(6, -8), (1, 2), (25, 9)]:
        total = sum((k*prod(ps)-shift) % q == 0 for ps in product(*groups) for q in qs)
        assert total == bilinear(groups, qs, k, shift)
        print("overlapping bands k, shift, hits", k, shift, total)


if __name__ == "__main__":
    overlap()
    for scale in (700, 1200, 1600):
        projection(scale)
