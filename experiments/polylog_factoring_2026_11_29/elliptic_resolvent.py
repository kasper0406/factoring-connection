"""One odd elliptic derivative via banded determinants over an unfactored modulus.

Requires python-flint. A polynomial in the series variable is stored as one
FLINT polynomial per coefficient in the power basis of the Legendre algebra.
"""

from flint import fmpz_mod_poly_ctx


class SeriesRing:
    def __init__(self, base, relation):
        self.base = base
        self.relation = relation
        self.degree = relation.degree()
        self.reductions = [(i, -int(relation[i])) for i in range(self.degree)
                           if relation[i]]
        self.zero = (base.zero(),) * self.degree
        self.one = (base.one(),) + self.zero[1:]

    def monomial(self, coefficient, exponent):
        return tuple(self.base(int(coefficient[i])).left_shift(exponent)
                     for i in range(self.degree))

    def add(self, first, second):
        return tuple(x + y for x, y in zip(first, second))

    def multiply(self, first, second):
        if self.degree == 1:
            return (first[0] * second[0],)
        raw = [self.base.zero() for _ in range(2 * self.degree - 1)]
        for i, x in enumerate(first):
            if x:
                for j, y in enumerate(second):
                    if y:
                        raw[i + j] += x * y
        for k in reversed(range(self.degree, len(raw))):
            if raw[k]:
                for i, c in self.reductions:
                    raw[k - self.degree + i] += raw[k] * c
        return tuple(raw[:self.degree])

    def inverse_series(self, denominator, precision):
        if self.degree == 1:
            return (denominator[0].inverse_series_trunc(precision),)
        inverse = self.one
        size = 1
        while size < precision:
            size = min(2 * size, precision)
            cut = tuple(q.truncate(size) for q in denominator)
            product = self.multiply(cut, inverse)
            correction = tuple(2 * e - p.truncate(size)
                               for e, p in zip(self.one, product))
            inverse = tuple(p.truncate(size) for p in self.multiply(inverse, correction))
        return inverse


def derivative_value(base, relation, order, u):
    """Return P_order(u) mod the supplied monic relation, using only public inputs."""
    if order < 1 or order % 2 != 1 or relation.degree() < 1 or not relation.is_monic():
        raise ValueError("expected a positive odd order and a nonconstant monic relation")
    k = (order - 1) // 2
    lam = base.gen() % relation
    f = [u * (u - 1) * (u - lam), 3 * u**2 - 2 * u * (1 + lam) + lam,
         3 * u - 1 - lam, base.one()]
    width = 3 if f[0] else 2
    rows = (2 * k // 3 if width == 3 else k // 2) + 1
    ring = SeriesRing(base, relation)

    def entry(row, col):
        ell = row - col + 2
        return 2 * (2 * col + ell) * (col + ell - 1) * f[ell]

    def companion(i):
        down = entry(i + 1, i)
        top = [ring.add(ring.one, ring.monomial(-entry(i, i), 1)),
               ring.monomial((-entry(i, i + 1) * down) % relation, 2)]
        if width == 3:
            top.append(ring.monomial((-entry(i, i + 2) * down * entry(i + 2, i + 1))
                                     % relation, 3))
        return [top] + [[ring.one if j == h else ring.zero for j in range(width)]
                        for h in range(width - 1)]

    def block(lo, hi):
        if hi - lo == 1:
            return companion(lo)
        mid = (lo + hi) // 2
        left, right = block(lo, mid), block(mid, hi)
        result = []
        for row in left:
            new_row = []
            for col in zip(*right):
                total = ring.zero
                for x, y in zip(row, col):
                    if any(x) and any(y):
                        total = ring.add(total, ring.multiply(x, y))
                new_row.append(total)
            result.append(new_row)
        return result

    matrix = block(0, rows)
    denominator, numerator = matrix[0][0], matrix[1][0]
    inverse = ring.inverse_series(denominator, k + 1)
    moment = ring.multiply(numerator, inverse)
    return base([2 * int(component[k]) for component in moment])


def scalar_value(n, lam, order, u):
    base = fmpz_mod_poly_ctx(n)
    return int(derivative_value(base, base.gen() - lam, order, u)[0])
