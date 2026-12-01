"""Small exact check of a rectangular Schur jet on four copies of the CM -7 curve."""
from itertools import product
from math import gcd
from random import Random


def binomial_rows(order, mod):
    rows = [[1]]
    while len(rows) <= order:
        row = rows[-1]
        rows.append([1, *[(a + b) % mod for a, b in zip(row, row[1:])], 1])
    return rows


def jets(mod, order):
    """All derivatives of (1-t*v)^-1 at P using the public curve, modulo mod."""
    rows = binomial_rows(order, mod)
    x, v = [2], [0]
    for j, row in enumerate(rows[:-1]):
        x_square = sum(c * x[k] * x[j-k] for k, c in enumerate(row))
        x.append(v[j])
        v.append((6*x_square - 3*x[j] - 4*(j == 0)) % mod)
    table = []
    for t in range(mod):
        w = [1]
        for j, row in enumerate(rows[1:], 1):
            w.append(t * sum(c*v[k]*w[j-k] for k, c in enumerate(row) if k) % mod)
        table.append(w)
    return rows, table


def minor(grade, params, mod, rows, table):
    a, b, c, d = (table[t % mod] for t in params)
    return sum((-1)**j * weight * a[grade-j] * b[j] * c[j] * d[grade-j]
               for j, weight in enumerate(rows[grade]) if weight) % mod


def curve_trace(mod):
    points = 1 + sum((y*y + x*y - x**3 + x*x + 2*x + 1) % mod == 0
                     for x, y in product(range(mod), repeat=2))
    return mod + 1 - points


def check():
    p, q, n = 5, 11, 55
    # The first calculation gets only n, the public curve, grades, and parameter tuples.
    grades = (1, 2, 3, 4, 5, 11, 55)
    rows, table = jets(n, max(grades))
    rng = Random(20261129)
    probes = [(1, 2, 3, 4), *(tuple(rng.randrange(n) for _ in range(4)) for _ in range(60))]
    reference = {s: jets(s, max(grades)) for s in (p, q)}
    traces = [curve_trace(s) for s in (p, q)]
    assert traces[0] == 0 and traces[1] % q
    print(f"curve traces at 5, 11: {traces}")
    for grade in grades:
        for params in probes:
            v = minor(grade, params, n, rows, table)
            for s in (p, q):
                assert v % s == minor(grade, params, s, *reference[s])
        # Known primes are used only to score and independently verify the local prediction.
        nonzero = [sum(bool(minor(grade, t, s, *reference[s]))
                       for t in product(range(s), repeat=4)) for s in (p, q)]
        assert (nonzero[0] == 0) == (grade >= p)
        assert nonzero[1] > 0
        value = minor(grade, probes[0], n, rows, table)
        print(f"K={grade}: nonzero {nonzero[0]}/{p**4}, {nonzero[1]}/{q**4}; "
              f"residue {value}, gcd {gcd(value,n)}")
    for s in (p, q):
        local_rows, local_table = reference[s]
        h = curve_trace(s) % s
        for params in product(range(s), repeat=4):
            left = minor(s, params, s, local_rows, local_table)
            right = h**2 * minor(1, params, s, local_rows, local_table)
            assert (left-right) % s == 0


if __name__ == "__main__":
    check()
