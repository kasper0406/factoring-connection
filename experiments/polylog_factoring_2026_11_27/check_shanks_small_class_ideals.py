"""Check short class summands against independently constructed prime and product ideals."""
import argparse
from itertools import product
from math import gcd

from flint import fmpz_mat

from check_cubic_partial_orders import sigma
from check_promised_cubic_norms import multiplication_matrix
from check_shanks_split_seeds import cubic, roots_from_seed
from shanks_principal_generator import root_ideal
from shanks_public_class_scan import lifted_roots, local_factor
from shanks_small_class_ideals import (factor_from_short_summand, ideal_basis, product_ideal,
                                      scale_product, scaled_inverse, small_class_ideals)


def index(rows):
    return abs(int(fmpz_mat(rows).det()))


def coprime_copy(t, n, d, root):
    """Make an equivalent ideal with index coprime to n (test input preparation)."""
    original = root_ideal(d, root)
    for k in range(n):
        r = root+d*k
        h, rem = divmod(cubic(r, t), d)
        assert rem == 0
        if gcd(h, n) == 1:
            quotient = [r*r-t*r-t-3, r-t, 1]
            masked = scale_product(t, original, quotient, d)
            assert index(masked) == h*h
            return masked
    raise AssertionError("no coprime representative in fixture")


def check_multiple_outputs():
    p = 10009
    t = (p**3-3)//2
    root = ideal_basis(root_ideal(p, 1))
    square = product_ideal(t, root, root)
    complement = scaled_inverse(t, root)
    assert square != complement and index(square) == index(complement) == p*p
    found = small_class_ideals(t, complement, p*p)
    assert square in found and complement in found
    print(f"Multiple-output check: recovered {len(found)} primitive ideals at bound {p*p}.")


def check_public_subgroup():
    n = 35
    t = (n**5-3)//2
    unit = ideal_basis([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    base = ideal_basis(root_ideal(n, 1))
    conjugate = ideal_basis([sigma(row, t) for row in base])
    first = unit
    nonempty = 0
    for i in range(5):
        representative = first
        for j in range(5):
            ideals = small_class_ideals(t, representative, n-1)
            if ideals:
                nonempty += 1
            assert all(gcd(index(ideal), n) == 1 for ideal in ideals)
            representative = product_ideal(t, representative, conjugate)
        first = product_ideal(t, first, base)
    print(f"All 25 public classes at n=35 excluded, {nonempty} with a small ideal.")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--subgroup", action="store_true", help="also scan all 25 public classes")
    args = parser.parse_args()
    total = 0
    for d, e in [(5, 7), (7, 11), (11, 13), (7, 7), (25, 7), (101, 103)]:
        n = d*e
        t = (n**5-3)//2
        target = ideal_basis(root_ideal(n, 1))
        assert product_ideal(t, root_ideal(d, 1), root_ideal(e, 1)) == target
        fifth = target
        for _ in range(4):
            fifth = product_ideal(t, fifth, target)
        assert fifth == ideal_basis([[int(v) for v in row] for row in
                                    multiplication_matrix([-1, 1, 0], t).T.tolist()])
        for divisor in sorted({d, e}):
            masked = coprime_copy(t, n, divisor, 1)
            decoded = small_class_ideals(t, masked, n-1)
            assert decoded == [ideal_basis(root_ideal(divisor, 1))]
            assert gcd(index(masked), n) == 1
            assert gcd(index(decoded[0]), n) == divisor
            assert factor_from_short_summand(n, masked) == divisor
            total += 1
        print(f"n={n}: recovered the supplied short summand classes; I^5=(theta-1).")

    n = 35
    t = (n**5-3)//2
    local_p, local_q = roots_from_seed(5, 1), roots_from_seed(7, 1)
    decoded_ideals = set()
    split_count = 0
    roots, modulus = lifted_roots(n, t, n)
    for a, b in product(local_p, local_q):
        r = a+5*((b-a)*pow(5, -1, 7) % 7)
        assert cubic(r, t) % n == 0
        masked = coprime_copy(t, n, n, r)
        found = small_class_ideals(t, masked, n)
        assert found == [ideal_basis(root_ideal(n, r))]
        decoded_ideals.add(found[0])
        split_count += local_factor(n, found[0], roots, modulus) in (5, 7)
    assert len(decoded_ideals) == 9 and split_count == 6
    assert not small_class_ideals(t, root_ideal(n, 1), n-1)
    print(f"{total} supplied summands, nine distinct norm-35 ideals, one empty search.")
    check_multiple_outputs()
    if args.subgroup:
        check_public_subgroup()


if __name__ == "__main__":
    main()
