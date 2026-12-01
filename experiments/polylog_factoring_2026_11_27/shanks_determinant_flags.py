"""Compressed positive-quadrant chains for the three split-fiber determinant readings."""
import argparse
from math import gcd
from random import Random

from flint import fmpz_mat
from sympy import primerange

from hyperbola_hull_sieve import corner_chain
from shanks_auxiliary_powers import auxiliary_powers
from shanks_class_minimum import class_minimum
from shanks_principal_generator import root_ideal
from shanks_public_class_scan import lifted_roots, local_factor
from shanks_small_class_ideals import scaled_inverse
from shanks_small_norm_search import norm


def row_hnf(rows):
    return [tuple(int(x) for x in row) for row in fmpz_mat(rows).hnf().tolist() if any(row)]


def linear_part(ideal):
    """Basis of pairs (a,b) for which a+b*theta lies in an integral cubic ideal."""
    ordered = row_hnf([(c, a, b) for a, b, c in ideal])
    return [(a, b) for c, a, b in ordered if c == 0]


def root_description(ideal):
    """Return g,d,r with linear_part = g*{(a,b): a+b*r=0 mod d}, for primitive U."""
    linear = linear_part(ideal)
    g = gcd(*(v for row in linear for v in row))
    basis = row_hnf([(b//g, a//g) for a, b in linear])
    (one, minus_root), (zero, d) = basis
    if (one, zero) != (1, 0):
        raise ValueError("expected a primitive cubic ideal")
    return g, d, -minus_root % d


def positive_vertices(rows):
    """Candidate minima of X*Y*(X+Y) for X,Y>0 in the given rank-two lattice."""
    (h, c), (_, d) = row_hnf(rows)
    if c == 0:
        return {(h, d)}
    e = gcd(c, d)
    # In coefficients for the HNF basis, these two rays are the coordinate axes.
    chain = corner_chain((0, 1), (d//e, -c//e))
    vertices = {(h*k, c*k+d*j) for k, j in chain[1:-1]}
    # Removing the axes clips the two unbounded edges of the positive hull.
    vertices.add((h, c))
    vertices.add((h*pow(c//e, -1, d//e), e))
    return vertices


# Up to simultaneous negation, each open sector has X,Y>0, and the remaining
# absolute reading is X+Y. Each entry gives the pair of linear forms in (a,b).
SECTORS = (((1, 1), (1, -2)), ((-1, 2), (2, -1)), ((1, 1), (-2, 1)))


def readings(a, b):
    return a+b, a-2*b, 2*a-b


def flag_candidates(lattice):
    """Return linear elements covering every minimum of the nonzero split product."""
    result = set()
    for (i, j), (k, l) in SECTORS:
        det = i*l-j*k
        image = [(i*a+j*b, k*a+l*b) for a, b in lattice]
        for x, y in positive_vertices(image):
            a, rem_a = divmod(l*x-j*y, det)
            b, rem_b = divmod(i*y-k*x, det)
            assert not (rem_a or rem_b)
            if a < 0 or (a == 0 and b < 0):
                a, b = -a, -b
            result.add((a, b))
    return sorted(result)


def split_product(point):
    x, y, z = readings(*point)
    return abs(x*y*z)


def proper_gcd(n, value):
    if not value:
        return None
    while value % n == 0:
        value //= n
    divisor = gcd(value, n)
    return divisor if 1 < divisor < n else None


def trial(n, lattice):
    points = flag_candidates(lattice)
    least = min(map(split_product, points))
    winners = [point for point in points if split_product(point) == least]

    def first_hit(candidates):
        for point in candidates:
            for value in readings(*point):
                divisor = proper_gcd(n, value)
                if divisor:
                    return point, divisor
        return None

    return first_hit(winners), first_hit(points), len(points)


def unit_certificate(n, t, ideal, point):
    """Lift a linear determinant to two units mod n in the ideal J=u/U."""
    u = abs(int(fmpz_mat(ideal).det()))
    if gcd(u, n) != 1:
        return None
    basis = scaled_inverse(t, ideal)
    hnf, change = fmpz_mat([[-b-t*c, c] for a, b, c in basis]).hnf(transform=True)
    (h, offset), (_, k), (zero1, zero2) = hnf.tolist()
    assert zero1 == zero2 == 0
    i, rem = divmod(point[0], int(h))
    j, rem2 = divmod(point[1]-i*int(offset), int(k))
    assert rem == rem2 == 0
    row, other = (change*fmpz_mat(basis)).tolist()[:2]
    a, b, c = [int(i*x+j*y) for x, y in zip(row, other)]
    assert (-b-t*c, c) == point
    # For distinct primes above 5 there are at most six forbidden shifts among
    # 0,...,6. With 5 as a factor, one good residue mod 5 has four chances
    # modulo the other prime within 0,...,19.
    for shift in range(20):
        constant = a+shift*u
        absolute = norm(t, constant+(t+2)*c, b+t*c, -c)
        if gcd(absolute, n) == 1:
            roots = (1, -2, -pow(2, -1, n))
            values = [(constant+b*r+c*r*r)%n for r in roots]
            raw = [(u*(values[j]-values[k])) % n for j, k in ((1, 2), (0, 2), (0, 1))]
            divisors = [gcd(n, x) for x in raw]
            assert all(gcd(n, x) == 1 for x in values)
            assert sorted(divisors) == sorted(gcd(n, x) for x in readings(*point))
            return u, (constant, b, c), values, divisors
    return None


def experiment(n, controls, seed, certificate=False):
    if controls < 0:
        raise ValueError("expected a nonnegative control count")
    if n < 25 or gcd(n, 6) != 1:
        raise ValueError("expected n >= 25 coprime to 6")
    t = (n**5-3)//2
    first = next(auxiliary_powers(n, t, primerange(5, 258)), None)
    if first is None:
        print(f"n={n} no auxiliary prime found", flush=True)
        return
    ell, exponent, modulus, root = first
    u, ideal = class_minimum(t, scaled_inverse(t, root_ideal(modulus, root)))
    g, d, r = root_description(ideal)
    assert g*g*d == u and (r**3-t*r*r-(t+3)*r-1)%d == 0
    base = local_factor(n, ideal, *lifted_roots(n, t, t*t+3*t+9))
    winner, any_point, count = trial(n, linear_part(ideal))

    def divisor(hit):
        return hit[1] if hit else None

    rng = Random(seed+n)
    minima = all_points = size = 0
    for _ in range(controls):
        residue = rng.randrange(d)
        win, any_win, length = trial(n, [(g*d, 0), (-g*residue, g)])
        minima += bool(win)
        all_points += bool(any_win)
        size += length
    print(f"n={n} ell={ell}^{exponent} local={base} minimum={divisor(winner)} "
          f"all={divisor(any_point)} vertices={count} controls={controls} "
          f"hits={minima},{all_points} total_control_vertices={size}", flush=True)
    if certificate and any_point:
        point, _ = winner or any_point
        print(f"linear={point}, index={u}, certificate={unit_certificate(n, t, ideal, point)}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, nargs="+")
    parser.add_argument("--controls", type=int, default=256)
    parser.add_argument("--seed", type=int, default=41031)
    parser.add_argument("--certificate", action="store_true")
    args = parser.parse_args()
    for n in args.n:
        experiment(n, args.controls, args.seed, args.certificate)
