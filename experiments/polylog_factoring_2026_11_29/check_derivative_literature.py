"""Exact checks for the elliptic derivative coefficient and candidate doubling laws."""

from itertools import combinations_with_replacement
from math import factorial, gcd, isqrt

from flint import ctx, fmpq, fmpq_series, fmpz, fmpz_poly, nmod_mat, nmod_poly


def derivative_polynomials(x, a, b, last):
    cubic = x**3 + a*x + b
    first = cubic.derivative()
    second = first.derivative()
    current = 0*x + 2
    values = [current]
    for _ in range(last):
        current = (2*second*current + 6*first*current.derivative()
                   + 4*cubic*current.derivative().derivative())
        values.append(current)
    return values


def check_coefficient_formula():
    last = 24
    ctx.cap = 2*last + 8
    t = fmpq_series([0, 1])
    x = fmpz_poly([0, 1])
    count = 0
    for a, b in ((-35, -98), (-1, 0), (0, 1), (2, 3)):
        log_derivative = (1 + a*t**4 + b*t**6).rsqrt()
        logarithm = log_derivative.integral()
        inverse = logarithm.reversion()
        # The series logarithm(t)/t has constant coefficient 1.
        ratio = fmpq_series(logarithm.coeffs()[1:]).inv()
        values = derivative_polynomials(x, a, b, last)
        for u in (-3, 0, 1, 7):
            kernel = inverse**2 / (1 - u*inverse**2)
            weight = (1 - u*t**2).inv()**2
            for k, poly in enumerate(values):
                order = 2*k + 1
                from_kernel = factorial(order+1) * kernel[order+1]
                from_lagrange = 2*factorial(order) * (weight*ratio**(order+1))[order-1]
                assert from_kernel == from_lagrange == poly(u)
                count += 1
        for k in range(3, last+1):
            poly = values[k]
            lead = factorial(2*k+2)
            assert poly[k] == lead and poly[k-1] == 0
            assert 5*poly[k-2] == lead*(k-1)*a
            assert 7*poly[k-3] == lead*(k-2)*b
    print("Exact kernel and Lagrange comparisons:", count)


def check_collision():
    modulus = 253
    x = nmod_poly([0, 1], modulus)
    values = derivative_polynomials(x, -35, -98, 8)
    current = [int(values[4](u)) for u in (21, 35)]
    doubled = [int(values[8](u)) for u in (21, 35)]
    assert current == [227, 227] and doubled == [46, 189]
    assert [gcd(v, modulus) for v in doubled] == [23, 1]
    print("Order 9 and order 17 modulo 253:", current, doubled)


def residue(value, modulus):
    return int(value.numerator) * pow(int(value.denominator), -1, modulus) % modulus


def check_scaled_coefficient():
    primes = [s for s in range(11, 80) if fmpz(s).is_prime()]
    max_m = isqrt(2*primes[-1]**2)
    ctx.cap = max_m + 2
    t = fmpq_series([0, 1])
    a, b = -35, -98
    coefficients = (1 + a*t**4 + b*t**6).rsqrt()
    polys = derivative_polynomials(fmpz_poly([0, 1]), a, b, max_m//2)
    pairs = cases = proper = 0
    for p in primes:
        for q in primes:
            if not p < q < 2*p:
                continue
            n = p*q
            if q == 2*p-1:
                assert isqrt(8*n+1) == 4*p-1
                continue
            m = 2*(isqrt(2*n)//2)
            assert q < m < 2*p and gcd(factorial(m)//n, n) == 1
            pairs += 1
            regular = fmpq_series([coefficients[i]/(i+1) if i+1 not in (p, q)
                                   else 0 for i in range(m-1)])
            singular = q*coefficients[p-1]*t**(p-1) + p*coefficients[q-1]*t**(q-1)
            correction = -2 * regular.inv()**(m+1) * singular
            for u in (0, 1, 2, 7):
                derivative = int(polys[m//2-1](u))
                scaled = residue(fmpq(n*derivative, factorial(m)), n)
                recovered = residue((correction/(1-u*t**2)**2)[m-2], n)
                assert scaled == recovered
                assert gcd(scaled, n) == gcd(derivative, n)
                proper += 1 < gcd(scaled, n) < n
                cases += 1
                if (p, q, u) == (11, 17, 0):
                    assert (m, scaled, derivative % n) == (18, 136, 17)
    print("Balanced scaled-coefficient comparisons:", pairs, "pairs,", cases,
          "values,", proper, "proper gcds")


def check_three_neighbours():
    for prime in (1009, 1013):
        x = nmod_poly([0, 1], prime)
        values = derivative_polynomials(x, -35, -98, 128)
        for k in (16, 32, 64):
            window = [0*x + 1, *values[k-1:k+2]]
            products = [x**e * left * right
                        for left, right in combinations_with_replacement(window, 2)
                        for e in range(3)]
            cols = [*products, values[2*k]]
            height = 1 + max(p.degree() for p in cols)
            rows = [[int(p[i]) for p in cols] for i in range(height)]
            # Independence of all 31 integer polynomials also follows over Q.
            assert nmod_mat(rows, prime).rank() == len(cols) == 31
        print("Full 31-column rank for k = 16, 32, 64 modulo", prime)


if __name__ == "__main__":
    check_coefficient_formula()
    check_collision()
    check_scaled_coefficient()
    check_three_neighbours()
