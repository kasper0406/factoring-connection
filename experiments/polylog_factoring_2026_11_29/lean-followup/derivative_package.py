"""A tridiagonal resolvent for D^n(1-Tv)^(-1) at a two-torsion point.

Input model v^2 = f1*z + f2*z^2 + f3*z^3, point (z,v)=(0,0),
and invariant derivative Dz=v, Dv=F'/2. Requires python-flint.
"""

from flint import fmpz_mod_poly_ctx


def packaged_value(nmod, order, parameter, coefficients):
    """Return the exact scalar with no division by the derivative order or T."""
    if nmod < 3 or nmod % 2 == 0 or order < 0 or len(coefficients) != 3:
        raise ValueError("expected an odd modulus >=3, nonnegative order, and three coefficients")
    first, second, third = (c % nmod for c in coefficients)
    t = parameter % nmod
    half = (nmod + 1) // 2
    k, odd = divmod(order, 2)
    coefficients = (0, first, second, third)
    series = [1]
    for i in range(1, k + 1):
        series.append(t*t * sum(coefficients[j] * series[i-j]
                                for j in range(1, min(3, i) + 1)) % nmod)

    def jet_entry(col, ell):
        doubled = 2*col*(col-1) + (1+2*odd)*ell*col + odd*ell*(ell-1)
        return doubled * half * coefficients[ell] % nmod

    poly = fmpz_mod_poly_ctx(nmod)
    zero, one = poly.zero(), poly.one()

    def local(i):
        above = jet_entry(i + 1, 1)
        diagonal = jet_entry(i, 2)
        below = jet_entry(i, 3)
        a = poly([1, -diagonal])
        b = poly([0, 0, -above*below])
        c = poly(series[i])
        e = poly([0, above])
        # Last column is (0,0,e), stored separately from the leading 2x2 block.
        return a, b, one, zero, c, zero, e

    def block(lo, hi):
        if lo + 1 == hi:
            return local(lo)
        mid = (lo + hi) // 2
        a, b, c, d, u, v, e = block(lo, mid)
        A, B, C, D, U, V, E = block(mid, hi)
        return (a*A + b*C, a*B + b*D, c*A + d*C, c*B + d*D,
                u*A + v*C + e*U, u*B + v*D + e*V, e*E)

    # The right boundary vector is (K_r,K_{r+1},B_r)=(1,0,0).
    determinant, _, _, _, numerator, _, _ = block(0, k + 1)
    value = int((numerator * determinant.inverse_series_trunc(k + 1))[k])
    if odd:
        value = value * t * first * half
    return value % nmod


def direct_value(nmod, order, parameter, coefficients):
    """Independent quotient differentiation using pairs a(z)+v*b(z)."""
    poly = fmpz_mod_poly_ctx(nmod)
    f = poly([0, *coefficients])
    h = ((nmod + 1) // 2) * f.derivative()
    t = parameter % nmod
    a, b = poly.one(), poly.zero()
    for k in range(order):
        da, db = f*b.derivative()+h*b, a.derivative()
        a, b = (da-t*f*db+(k+1)*t*h*a, db-t*da+(k+1)*t*h*b)
    return int(a[0])


if __name__ == '__main__':
    from argparse import ArgumentParser
    from math import gcd
    from time import perf_counter

    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--bench', action='store_true')
    args = parser.parse_args()
    # The first triple is v^2=4*x^3-3*x^2-8*x-4 translated to x=2.
    comparisons = 0
    for mod in (9, 25, 35, 55, 77, 175):
        for coeffs in ((28, 21, 4), (-1, 0, 1), (6, 0, 0)):
            for t in (0, 1, 5):
                for n in (0, 1, 2, 6, 15, 24, 45):
                    assert packaged_value(mod, n, t, coeffs) == direct_value(mod, n, t, coeffs)
                    comparisons += 1
    values = [packaged_value(55, 110, t, (28, 21, 4)) for t in range(55)]
    assert values[1] == 15 and sum(gcd(v, 55) == 5 for v in values) == 50
    print(f"{comparisons} comparisons plus N=55 packaged order 110 for all T")
    if args.bench:
        mod = 1_000_003 * 1_000_033
        for n in (256, 512, 1024, 2048, 4096, 8192):
            start = perf_counter()
            val = direct_value(mod, n, 7, (28, 21, 4))
            middle = perf_counter()
            assert packaged_value(mod, n, 7, (28, 21, 4)) == val
            end = perf_counter()
            print(f"{n:5d} direct {middle-start:.4f}s   continuant {end-middle:.4f}s", flush=True)
