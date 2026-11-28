"""Search public torsion translates of powers of auxiliary degree-one primes."""
import argparse
from math import gcd

from flint import fmpz_mat
from sympy import primerange

from check_cubic_partial_orders import sigma
from check_shanks_split_seeds import cubic
from shanks_class_minimum import class_minimum
from shanks_principal_generator import root_ideal
from shanks_public_class_scan import lifted_roots, local_factor
from shanks_small_class_ideals import ideal_basis, product_ideal, scaled_inverse, small_class_ideals


def torsion_representatives(n, t):
    unit = ideal_basis([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    base = ideal_basis(root_ideal(n, 1))
    conjugate = ideal_basis([sigma(row, t) for row in base])
    classes = []
    first = unit
    for _ in range(5):
        current = first
        for _ in range(5):
            classes.append(current)
            current = product_ideal(t, current, conjugate)
        first = product_ideal(t, first, base)
    return classes


def auxiliary_powers(n, t, primes):
    selected = 0
    for ell in primes:
        if gcd(ell, n*(t*t+3*t+9)) != 1:
            continue
        residues = [r for r in range(ell) if cubic(r, t) % ell == 0]
        if not residues:
            continue
        assert len(residues) == 3
        selected += 1
        r = residues[0]  # the other two conjugate the complete torsion scan
        modulus = ell
        exponent = 1
        while modulus <= n**6:
            if modulus >= n**4:
                yield ell, exponent, modulus, r
            modulus *= ell
            derivative = 3*r*r-2*t*r-(t+3)
            r = (r-cubic(r, t)*pow(derivative, -1, modulus)) % modulus
            exponent += 1
        if selected == 2:
            break


def scan(n):
    if n < 25 or gcd(n, 6) != 1:
        raise ValueError("expected n >= 25 coprime to 6")
    t = (n**5-3)//2
    twists = torsion_representatives(n, t)
    bound = (t-2)//(128*n*n)
    roots, precision = lifted_roots(n, t, bound)
    powers = classes = small = total = 0
    hits = []
    for ell, e, modulus, r in auxiliary_powers(n, t, primerange(5, 258)):
        powers += 1
        auxiliary = ideal_basis(root_ideal(modulus, r))
        inverse = scaled_inverse(t, auxiliary)
        for h, twist in enumerate(twists):
            representative = product_ideal(t, twist, inverse)
            ideals = small_class_ideals(t, representative, bound, power_base=n)
            classes += 1
            total += len(ideals)
            for ideal in ideals:
                norm = abs(int(fmpz_mat(ideal).det()))
                small += norm < n
                divisor = local_factor(n, ideal, roots, precision)
                if divisor:
                    hits.append((ell, e, h, norm, divisor))
    return powers, classes, small, total, hits


def minimum_scan(n, limit):
    """Use the first auxiliary power and test at most 25 public translates."""
    if n < 25 or gcd(n, 6) != 1 or not 1 <= limit <= 25:
        raise ValueError("expected n >= 25 coprime to 6 and 1 <= limit <= 25")
    t = (n**5-3)//2
    first = next(auxiliary_powers(n, t, primerange(5, 258)), None)
    if first is None:
        return None, 0, None
    ell, exponent, modulus, r = first
    inverse = scaled_inverse(t, root_ideal(modulus, r))
    roots, precision = lifted_roots(n, t, t*t+3*t+9)
    for count, twist in enumerate(torsion_representatives(n, t)[:limit], 1):
        representative = product_ideal(t, twist, inverse)
        minimum, ideal = class_minimum(t, representative)
        divisor = local_factor(n, ideal, roots, precision)
        if divisor:
            assert 1 < divisor < n and n % divisor == 0
            return (ell, exponent), count, (minimum, divisor)
    return (ell, exponent), limit, None


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--minima", type=int, default=0, help="test 1 to 25 full minima at the first auxiliary power")
    parser.add_argument("n", type=int, nargs="+")
    args = parser.parse_args()
    for n in args.n:
        if args.minima:
            auxiliary, count, hit = minimum_scan(n, args.minima)
            print(f"n={n} auxiliary={auxiliary} minima={count} hit={hit}", flush=True)
            continue
        powers, classes, small, total, hits = scan(n)
        print(f"n={n} powers={powers} classes={classes} short={small} total={total} hits={hits}", flush=True)
