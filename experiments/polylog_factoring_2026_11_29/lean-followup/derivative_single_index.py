"""Check the single-index degree and exact leading gcd without factoring the input polynomial."""
from collections import Counter
from math import gcd, isqrt

from flint import fmpz_mod_poly_ctx

from derivative_package import packaged_value


def dense_package(nmod, order, coeffs):
    """Return every T coefficient of D^order (1-Tv)^(-1) at the two-torsion point."""
    if order < 0 or nmod < 3 or nmod % 2 != 1:
        raise ValueError("expected nonnegative order and odd modulus >=3")
    k, odd = divmod(order, 2)
    half = (nmod + 1) // 2
    f = [0, *coeffs]
    row = [1]
    for _ in range(k):
        next_row = []
        for j in range(len(row) + 1):
            total = 0
            for ell in (1, 2, 3):
                i = j+ell-2
                if 0 <= i < len(row):
                    coeff = 2*j*(j-1) + (1+2*odd)*ell*j + odd*ell*(ell-1)
                    total += row[i] * coeff * half * f[ell]
            next_row.append(total % nmod)
        row = next_row
    output = [0] * (order + 1)
    # v^(2j+odd) = v^odd F(z)^j. Push multiplication by F onto the dual row.
    scale = f[1]*half if odd else 1
    for j in range(k + 1):
        output[2*j+odd] = scale*row[0] % nmod
        row = [sum(f[ell]*row[i+ell] for ell in range(1, min(3, len(row)-1-i)+1))
               % nmod for i in range(len(row)-1)]
    return fmpz_mod_poly_ctx(nmod)(output)


def ordinary(s, coeffs):
    ctx = fmpz_mod_poly_ctx(s)
    f = ctx([0, *coeffs])
    return bool((f ** ((s-1)//2))[s-1])


def fubini(nmod, order):
    # c(n+1,i)=i*(c(n,i)+c(n,i-1)), where c(n,i)=i!*S(n,i).
    row = [1]
    for _ in range(order):
        row = [0] + [i*(row[i-1] + (row[i] if i < len(row) else 0)) % nmod
                     for i in range(1,len(row)+1)]
    return fmpz_mod_poly_ctx(nmod)(row)


def hankel_det(moments, size, ring):
    matrix = [[moments[i+j] for j in range(size)] for i in range(size)]
    previous = ring.one()
    sign = 1
    for k in range(size - 1):
        if not matrix[k][k]:
            pivot = next(i for i in range(k+1, size) if matrix[i][k])
            matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
            sign *= -1
        pivot = matrix[k][k]
        for i in range(k+1, size):
            for j in range(k+1, size):
                numerator = matrix[i][j]*pivot - matrix[i][k]*matrix[k][j]
                quotient, remainder = divmod(numerator, previous)
                assert not remainder
                matrix[i][j] = quotient
        previous = pivot
    return sign*matrix[-1][-1]


def main():
    primes = [i for i in range(3, 30) if all(i % j for j in range(2,isqrt(i)+1))]
    first = (28, 21, 4)
    situations = Counter()
    controls = 0
    for p in primes:
        for q in primes:
            if q <= p:
                continue
            n = p*q
            scalar = fubini(n, n)
            assert scalar.degree() == p and gcd(int(scalar[p]), n) == p
            controls += 1
            if n % 7 == 0:
                continue
            value = dense_package(n, n, first)
            for t in (0, 1, 7):
                assert int(value(t)) == packaged_value(n, n, t, first)
            op, oq = ordinary(p,first),ordinary(q,first)
            situations[op,oq] += 1
            j = 1+(n-1)%(p-1)
            assert value.degree() == (p if oq else j if op else -1)
            if oq or op:
                assert gcd(n, int(value.leading_coefficient())) == (p if oq else q)
    print(f"Fubini control: {controls} distinct odd semiprimes; degree equals smaller prime in all")
    print("CM degree and leading gcd by (smaller ordinary, larger ordinary):", sorted(situations.items()))
    for prime in (3, 5, 11, 13, 17):
        ring = fmpz_mod_poly_ctx(prime)
        moments = [dense_package(prime, n, first) for n in range(2*prime-1)]
        det = hankel_det(moments, prime, ring)
        expected = (-1)**(prime*(prime-1)//2) * moments[prime-1].leading_coefficient()**prime
        assert det.degree() == prime*(prime-1) and det.leading_coefficient() == expected
    print("Five exact generic-Hankel determinant degrees and leading coefficients checked")
    n = 11 * 23
    value = dense_package(n, n, first)
    print(f"N={n}, degree={value.degree()}, leading coefficient={value.leading_coefficient()}, gcd={gcd(n,int(value.leading_coefficient()))}")


if __name__ == '__main__':
    main()
