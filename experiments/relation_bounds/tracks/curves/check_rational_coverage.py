"""Exact controls for projective contacts and the component count."""
from collections import Counter
from itertools import combinations_with_replacement
from math import lcm
import sympy as sp

t = sp.Symbol("t")


def check_map(d, p, labels, a, expected_odd):
    # Exchange the branch label a with infinity by z -> K/(z-a).
    k = lcm(*(i - a for i in labels if i != a))
    s, u, z = p
    v = sp.Matrix([k*(s-2*a*z), k*k*z, u-a*s+a*a*z]).applyfunc(sp.expand)
    labels = [0] + [k//(i-a) for i in labels if i != a]
    s, u, z = v
    forms = [z] + [u-i*s+i*i*z for i in labels]
    assert sp.degree(z, t) == d and sp.discriminant(z, t) != 0
    assert sp.degree(sp.gcd_list(list(v)), t) == 0
    assert sp.Matrix([[f.coeff(t, j) for j in range(d+1)] for f in v]).rank() == 3
    # Prime d and nonlinear image imply birationality.
    mult = Counter()
    for f in forms:
        poly = sp.Poly(f, t, domain=sp.QQ)
        mult[None] += d - poly.degree()
        for fac, e in poly.factor_list()[1]:
            mult[fac.monic()] += e
    mult = +mult
    odd = sum((1 if f is None else f.degree()) for f, e in mult.items() if e % 2)
    assert odd == expected_odd
    divisor = sp.Poly(sp.prod(f.as_expr()**(e-1) for f, e in mult.items()
                              if f is not None), t, domain=sp.QQ)
    cap = 3*d - 2
    loss = max(0, mult[None]-1)
    weight = divisor.degree() + loss
    assert weight >= cap+1
    # Independent coefficient directions, then impose all contact constraints.
    cols, constraints = [], []
    for normal in v.cross(v.diff(t)):
        for j in range(d+1):
            w = sp.Poly(normal*t**j, t, domain=sp.QQ)
            assert w.degree() <= cap
            cols.append([w.nth(i) for i in range(cap+1)])
            rem = w.rem(divisor)
            constraints.append([rem.nth(i) for i in range(divisor.degree())]
                               + cols[-1][cap+1-loss:])
    rank = sp.Matrix(cols).rank()
    assert rank == sp.Matrix(constraints).rank() == cap+1
    print(f"d={d} poles={d} odd={odd} weight={weight} rank={rank}")


def partitions(n, least=1):
    if n == 0:
        yield ()
    for i in range(least, n+1):
        for rest in partitions(n-i, i):
            yield (i,) + rest


def check_components():
    count = 0
    for d in range(2, 7):
        for n in range(6, 15, 2):
            for sizes in partitions(n):
                for i, j in combinations_with_replacement(range(len(sizes)+1), 2):
                    # Index len(sizes) means an unused odd place.
                    parts = []
                    for h, v in enumerate(sizes):
                        weight = (d*v - (i == h) - (j == h) + 1)//2
                        parts.append((weight < v, v, weight))
                    budget, total = 3*d, 0
                    for _, v, weight in sorted(parts):
                        if budget < v:
                            total += max(0, budget-1)
                            break
                        total += weight
                        budget -= v
                    assert total >= 3*d-1
                    count += 1
    print("component cases", count)


if __name__ == "__main__":
    check_map(2, [-2*(4*t*t+43*t-30), -4800*t, 1], [120, 80, 75, 96, 150], 120, 0)
    q = (2*t*t-9*t-3)/20
    check_map(3, [-5*(t-7)*q, 25*((1-7*t)*q-1), 1], [5, -5, 11, -10, 65], 11, 2)
    check_components()
