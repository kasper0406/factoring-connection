"""List small primitive ideals in a given class of a sufficiently large Shanks order."""
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd

from flint import fmpz_mat

from check_cubic_partial_orders import sigma
from check_promised_cubic_norms import multiply
from shanks_principal_generator import embedding_grid
from shanks_small_norm_search import norm


def ideal_basis(rows):
    """Canonical row basis in the power basis, from integral ideal generators as a Z-lattice."""
    normal = fmpz_mat(rows).hnf()
    basis = tuple(tuple(int(v) for v in row) for row in normal.tolist() if any(row))
    if len(basis) != 3:
        raise ValueError("expected a full-rank lattice")
    return basis


def product_ideal(t, left, right):
    return ideal_basis([multiply(u, v, t) for u, v in product(left, right)])


def scaled_inverse(t, basis):
    """For invertible A, return N(A) A^(-1) as an integral ideal."""
    conjugate = [sigma(row, t) for row in basis]
    other = [sigma(row, t) for row in conjugate]
    return product_ideal(t, conjugate, other)


def scale_product(t, basis, alpha, divisor):
    """Multiply an ideal by alpha/divisor, checking integrality exactly."""
    rows = [multiply(row, alpha, t) for row in basis]
    if any(x % divisor for row in rows for x in row):
        raise ValueError("the scaled product is not integral")
    return ideal_basis([[x//divisor for x in row] for row in rows])


@lru_cache(maxsize=2)
def power_grid(n):
    """Return 91 integral matrices for the specialization 2t+3=n^5."""
    t = (n**5-3)//2
    root = Fraction(t+1)
    for _ in range(4):
        root = t+1 + 1/root + 1/(root+1)
    roots = (root, -1-1/root, -1/(root+1))
    denominator = n**50
    vandermonde = [[round(denominator*x) for x in (1, r, r*r)] for r in roots]
    cells = [(j, k, -j-k) for j in range(-5, 6) for k in range(-5, 6)
             if abs(j+k) <= 5]
    transforms = []
    for cell in sorted(cells, key=lambda triple: max(map(abs, triple))):
        rows = [[x*n**(5-e) for x in row] for row, e in zip(vandermonde, cell)]
        transforms.append(fmpz_mat(rows).transpose())
    return tuple(transforms)


def small_class_ideals(t, rows, bound, *, power_base=None):
    """List primitive ideals of norm <= bound equivalent to a supplied invertible ideal."""
    if bound < 1 or t < 4096*bound+7:
        raise ValueError("the proved listing range requires t >= 4096*bound + 7")
    if power_base is None:
        transforms = (matrix for matrix, _ in embedding_grid(t))
    else:
        if (power_base < 25 or power_base**5 != 2*t+3
                or 128*power_base**2*bound >= t-1):
            raise ValueError("outside the proved 91-cell listing range")
        transforms = power_grid(power_base)
    basis = ideal_basis(rows)
    index = abs(int(fmpz_mat(basis).det()))
    inverse = fmpz_mat(scaled_inverse(t, basis))
    if abs(int(inverse.det())) != index**2:
        raise ValueError("expected an invertible ideal of the Shanks order")

    result = set()
    for transform in transforms:
        embedded = inverse*transform
        _, change = embedded.lll(transform=True, delta=.99, gram="exact")
        alpha = [int(v) for v in (change*inverse).tolist()[0]]
        a, b, c = alpha
        absolute_norm = abs(norm(t, a+(t+2)*c, b+t*c, -c))
        candidate_norm, remainder = divmod(absolute_norm, index**2)
        if remainder:
            raise ArithmeticError("nonintegral ideal norm")
        if 1 <= candidate_norm <= bound:
            candidate = scale_product(t, basis, alpha, index)
            if gcd(*(x for row in candidate for x in row)) != 1:
                raise ArithmeticError("first reduced basis vector must be primitive")
            result.add(candidate)
            if bound**3 < 2*t+3:
                break  # Lemmermeyer-Pethő implies uniqueness throughout this range.
    return sorted(result)


def factor_from_short_summand(n, class_rows):
    """Recover a factor from a promised short summand in the order-five construction."""
    if n < 11 or gcd(n, 6) != 1:
        raise ValueError("expected n >= 11 coprime to 6")
    t = (n**5-3)//2
    base = n if n >= 25 else None
    for ideal in small_class_ideals(t, class_rows, n-1, power_base=base):
        divisor = gcd(n, abs(int(fmpz_mat(ideal).det())))
        if 1 < divisor < n:
            return divisor
    return None
