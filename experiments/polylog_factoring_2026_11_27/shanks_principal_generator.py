"""Decide principality for a supplied ideal of a Shanks power order (python-flint)."""
from fractions import Fraction
from itertools import product
from math import gcd, isqrt

from flint import fmpz_mat
from sympy import Matrix, primerange

from check_promised_cubic_norms import multiplication_matrix
from check_shanks_split_seeds import cubic
from shanks_small_norm_search import ceil_root, norm


def approximate_roots(t, precision):
    low = (t+1) << precision
    high = (t+2) << precision
    denominator = 1 << precision
    while high-low > 1:
        mid = (low+high)//2
        sign = (mid**3 - t*mid**2*denominator - (t+3)*mid*denominator**2
                - denominator**3)
        if sign < 0:
            low = mid
        else:
            high = mid
    r = Fraction(low, denominator)
    return r, -1-1/r, -1/(r+1)


def dyadic(k):
    return Fraction(1 << k) if k >= 0 else Fraction(1, 1 << -k)


def embedding_grid(t, hex_radius=None):
    """Yield integer approximations to the dyadically scaled embeddings."""
    height = (t+3).bit_length()+1
    precision = 32*(height+1)
    denominator = 1 << precision
    roots = approximate_roots(t, precision)
    extent = height if hex_radius is None else hex_radius
    exponents = sorted(range(-extent, extent+1), key=abs)
    third_extent = 2*extent if hex_radius is None else extent
    rows = []
    for r, limit in zip(roots, (extent, extent, third_extent)):
        values = (1, r, r*r)
        lookup = {}
        for power in range(-limit, limit+1):
            weight = dyadic(power)*denominator
            lookup[power] = [round(weight*x) for x in values]
        rows.append(lookup)
    for j, k in product(exponents, repeat=2):
        if abs(j+k) <= third_extent:
            yield fmpz_mat([rows[0][-j], rows[1][-k], rows[2][j+k]]).transpose(), denominator


def generator(t, coefficient_rows):
    """Return a generator of the ideal with the given full Z-basis, or None."""
    if t < 7:
        raise ValueError("expected a normalized parameter at least seven")
    basis = fmpz_mat(coefficient_rows)  # each row stores one coefficient vector
    index = abs(int(basis.det()))
    if not index:
        raise ValueError("expected full rank")
    real_radius = 4*ceil_root(index, 3)
    for transform, denominator in embedding_grid(t):
        radius = real_radius*denominator
        embedded = basis*transform
        reduced, change = embedded.lll(transform=True, delta=.99, gram="exact")
        determinant = abs(int(reduced.det()))
        # Columns of the inverse bound the coefficients of vectors in the ball.
        inverse = reduced.inv()
        limits = []
        for col in range(3):
            nums = [int(inverse[row,col]*determinant) for row in range(3)]
            limits.append(isqrt(radius*radius*sum(x*x for x in nums))//determinant)
        original = [[int(v) for v in row] for row in (change*basis).tolist()]
        for coeff in product(*(range(-limit, limit+1) for limit in limits)):
            if not any(coeff):
                continue
            a,b,c = [sum(coeff[row]*original[row][col] for row in range(3))
                     for col in range(3)]
            # Convert power-basis coordinates to (1,theta,sigma(theta)).
            signed = norm(t, a+(t+2)*c, b+t*c, -c)
            if abs(signed) == index:
                sign = 1 if signed > 0 else -1
                return [sign*a, sign*b, sign*c]
    return None


def root_ideal(n, r):
    return [[n, 0, 0], [-r, 1, 0], [-(r*r % n), 0, 1]]


def main():
    for t, alpha in [(7, [7, 3, -2]), (30, [10**15+1, -17, 19]),
                     (180, [2**60, 1, 4])]:
        original = multiplication_matrix(alpha, t)
        basis = [[int(v) for v in row] for row in original.T.tolist()]
        g = generator(t, basis)
        assert g and multiplication_matrix(g, t).det() == abs(original.det())
        assert all(x.is_Integer for x in original.inv()*Matrix(g))
        print(f"t={t}: independently verified generator, "
              f"index bit length {int(abs(original.det())).bit_length()}.")
    t = 30
    p, r = next((p,r) for p in primerange(5, 2*t+3)
                if gcd(t*t+3*t+9,p)==1 for r in range(p) if cubic(r,t)%p==0)
    assert generator(t, root_ideal(p,r)) is None
    print(f"t={t}: verified nonprincipal root ideal of index {p}.")


if __name__ == "__main__":
    main()
