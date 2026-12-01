"""Probe the full proved small-ideal listing range of the 25 public classes."""
import argparse
from math import gcd

from check_cubic_partial_orders import sigma
from check_shanks_split_seeds import cubic, roots_from_seed
from shanks_principal_generator import root_ideal
from shanks_small_class_ideals import ideal_basis, product_ideal, small_class_ideals


def lifted_roots(n, t, bound):
    # This precision exceeds each local valuation possible below the index bound.
    roots = list(roots_from_seed(n, 1))
    modulus = n
    precision = 1
    while precision <= bound.bit_length():
        modulus *= modulus
        for i, r in enumerate(roots):
            derivative = 3*r*r-2*t*r-(t+3)
            roots[i] = (r-cubic(r, t)*pow(derivative, -1, modulus)) % modulus
        precision *= 2
    return roots, modulus


def local_factor(n, ideal, roots, modulus):
    for r in roots:
        common = gcd(modulus, *(a+b*r+c*r*r for a, b, c in ideal))
        while common % n == 0:
            common //= n
        divisor = gcd(common, n)
        if 1 < divisor < n:
            return divisor
    return None


def scan(n):
    if n < 11 or gcd(n, 6) != 1:
        raise ValueError("expected n >= 11 coprime to 6")
    t = (n**5-3)//2
    bound = (t-7)//4096
    unit = ideal_basis([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    base = ideal_basis(root_ideal(n, 1))
    conjugate = ideal_basis([sigma(row, t) for row in base])
    third = ideal_basis([sigma(row, t) for row in conjugate])
    roots, modulus = lifted_roots(n, t, bound)

    diagonal = {unit}
    for degree in range(1, 5):
        if n**degree > bound:
            break
        for a in range(degree+1):
            for b in range(degree-a+1):
                c = degree-a-b
                if min(a, b, c):
                    continue
                ideal = unit
                for prime, exponent in zip((base, conjugate, third), (a, b, c)):
                    for _ in range(exponent):
                        ideal = product_ideal(t, ideal, prime)
                diagonal.add(ideal)

    found = set()
    first = unit
    for _ in range(5):
        representative = first
        for _ in range(5):
            found.update(small_class_ideals(t, representative, bound))
            representative = product_ideal(t, representative, conjugate)
        first = product_ideal(t, first, base)
    assert diagonal <= found
    factors = {d for ideal in found if (d := local_factor(n, ideal, roots, modulus))}
    print(f"n={n}, B={bound}, ideals={len(found)}, diagonal={len(diagonal)}, "
          f"additional={len(found-diagonal)}, factors={sorted(factors)}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, nargs="+")
    for n in parser.parse_args().n:
        scan(n)
