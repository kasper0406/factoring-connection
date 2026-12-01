"""Exact minimum index in a supplied invertible ideal class of a Shanks order."""
from itertools import product
from math import gcd, isqrt

from flint import fmpz_mat

from shanks_principal_generator import embedding_grid
from shanks_small_class_ideals import ideal_basis, scale_product, scaled_inverse
from shanks_small_norm_search import ceil_root, norm


def cross(u, v):
    return (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0])


def square_length(row):
    return sum(x*x for x in row)


def short_coefficients(rows, radius_squared):
    """Enumerate primitive vectors up to sign in a ball in a reduced row basis."""
    dual = [cross(rows[1], rows[2]), cross(rows[2], rows[0]), cross(rows[0], rows[1])]
    determinant = abs(sum(x*y for x, y in zip(rows[0], dual[0])))
    limits = [isqrt(radius_squared*square_length(row))//determinant for row in dual]
    for coeff in product(*(range(-b, b+1) for b in limits)):
        if next((x for x in coeff if x), 0) <= 0 or gcd(*coeff) != 1:
            continue
        x, y, z = coeff
        vector = [x*a+y*b+z*c for a, b, c in zip(*rows)]
        if square_length(vector) <= radius_squared:
            yield coeff


def class_minimum(t, rows):
    """Return the exact least index and one ideal attaining it (no index cutoff)."""
    if t < 7:
        raise ValueError("expected a normalized Shanks parameter t >= 7")
    basis = ideal_basis(rows)
    a = abs(int(fmpz_mat(basis).det()))
    inverse = fmpz_mat(scaled_inverse(t, basis))
    m = a*a
    if abs(int(inverse.det())) != m:
        raise ValueError("expected an invertible ideal")
    # a lies in J=a A^(-1), and corresponds to the supplied integral ideal itself.
    best, witness = a, (a, 0, 0)
    real_limit = 3*ceil_root(m*best, 3)
    height = (2*(t+3).bit_length()+2)//3+1
    for transform, denominator in embedding_grid(t, hex_radius=height):
        if best == 1:
            break
        reduced, change = (inverse*transform).lll(transform=True, delta=.99, gram="exact")
        embedded = [[int(v) for v in row] for row in reduced.tolist()]
        first_squared = square_length(embedded[0])
        radius_squared = min(16*first_squared, (real_limit*denominator)**2)
        if 4*radius_squared < first_squared:
            continue  # the first LLL length is at most twice the shortest
        original = [[int(v) for v in row] for row in (change*inverse).tolist()]
        for x, y, z in short_coefficients(embedded, radius_squared):
            b, c, d = [x*u+y*v+z*w for u, v, w in zip(*original)]
            absolute = abs(norm(t, b+(t+2)*d, c+t*d, -d))
            if absolute < best*m:
                best, rem = divmod(absolute, m)
                if rem:
                    raise ArithmeticError("nonintegral index")
                witness = (b, c, d)
                real_limit = 3*ceil_root(absolute, 3)
    ideal = scale_product(t, basis, witness, a)
    assert abs(int(fmpz_mat(ideal).det())) == best
    return best, ideal
