"""Unit-denominator Legendre Hasse evaluator and independent exact-path checks."""
from fractions import Fraction
from functools import cache
from math import comb, gcd, isqrt

from flint import fmpz, fmpz_mod_poly_ctx, nmod_mat

from exceptional_elliptic_sum import hasse_sum


def common_cutoff(n):
    """Cover both local Hasse degrees, including the endpoint q = 2p-1."""
    return (isqrt(2*n)-1)//2


def legendre_prefix(n, x, b):
    """Compute sum binom(2j,j)^2 (x/16)^j, 0 <= j <= b < least prime."""
    x %= n
    width = max(1, isqrt(b))
    count = b // width

    def step(j):
        up = x * (2*j - 1)**2
        return up, up, 4*j**2

    def block(v, lo, hi):
        if hi - lo == 1:
            return step(v + lo)
        mid = (lo + hi) // 2
        a, c, d = block(v, lo, mid)
        e, f, g = block(v, mid, hi)
        return e*a, f*a + g*c, g*d

    context = fmpz_mod_poly_ctx(n)
    polynomial = block(context.gen(), 1, width + 1)
    starts = [i * width for i in range(count)]
    entries = [v.multipoint_evaluate(starts) for v in polynomial]
    term = total = denom = 1

    def apply(a, c, d):
        nonlocal term, total, denom
        total = (int(c) * term + int(d) * total) % n
        term = int(a) * term % n
        denom = int(d) * denom % n

    for values in zip(*entries):
        apply(*values)
    for j in range(count * width + 1, b + 1):
        apply(*step(j))
    return total * pow(denom, -1, n) % n


@cache
def trace(s, lam):
    return -sum(int(fmpz(x*(x-1)*(x-lam)).jacobi(s)) for x in range(s))


def short_weierstrass(n, lam):
    shift = (1+lam) * pow(3, -1, n) % n
    return (lam-3*shift**2) % n, (lam*shift-2*shift**3) % n


def check_catalecticants():
    primes = [s for s in range(5, 252) if fmpz(s).is_prime()] + [1009]
    for s in primes:
        h = (s-1)//2
        t = h//2
        coefficients = [comb(h, j) % s for j in range(h+1)]
        hankel = nmod_mat(
            [[coefficients[i+j] for j in range(t+1)] for i in range(t+1)], s
        )
        assert hankel.rank() == t+1
        normalized = [c*c % s for c in coefficients] + [0]*(h-1)
        assert min(sum((c+v) % s != 0 for c in normalized) for v in range(s)) >= h-1
    print(f"{len(primes)} full modular Hankel ranks and power-support checks, "
          f"largest s={s}, rank={t+1}")


def check_stride_average():
    def term(n):
        return Fraction(comb(2*n, n), 4**n * (4*n+1))

    def endpoint(n):
        return Fraction(comb(2*n, n)*n*n, 4**n * (n+7))

    def average(n, d):
        return sum(endpoint(n+i) - sum(term(n+k) for k in range(i))
                   for i in range(d)) / d

    for n in range(5):
        for d in range(1, 11):
            residual = endpoint(n+d)-endpoint(n) - sum(term(n+i) for i in range(d))
            assert average(n+1, d)-average(n, d)-term(n) == residual / d
    print("50 exact rational checks of the stride-averaging identity")


def check():
    primes = [p for p in range(5, 80) if fmpz(p).is_prime()]
    curves = splits = landens = moduli = 0
    for p in primes:
        for q in primes:
            if not p < q < 2*p:
                continue
            n = p*q
            b = common_cutoff(n)
            m = 2*b+2
            # Independent exact formula for the cofactor sum from a public binomial.
            signed_row = (-1)**(m-1) * comb(n-1, m-1)
            cofactor_sum = (1 - signed_row) % n
            assert cofactor_sum == p+q
            moduli += 1
            for lam in (2, 3, 5, 7, 13, 19, 31):
                if gcd(lam*(1-lam), n) != 1:
                    continue
                unweighted = legendre_prefix(n, 1-lam, b)
                for s in (p, q):
                    assert unweighted % s == trace(s, lam % s) % s
                a, c = short_weierstrass(n, lam)
                assert cofactor_sum * unweighted % n == hasse_sum(n, a, c, m)
                curves += 1
                if fmpz(lam).jacobi(n) == -1:
                    u = legendre_prefix(n, lam, b)
                    v = legendre_prefix(n, pow(lam, -1, n), b)
                    if (trace(p, lam % p) % p or trace(q, lam % q) % q):
                        assert any(1 < gcd(k, n) < n for k in (u, u+v, u-v))
                        splits += 1
            for t in (2, 3, 5, 11, 19):
                if gcd(1+t, n) == 1:
                    x = 4*t*pow(1+t, -2, n) % n
                    assert legendre_prefix(n, x, b) == legendre_prefix(n, t*t, b)
                    landens += 1
    print(f"{moduli} balanced moduli, {curves} elliptic weighted/unweighted checks, "
          f"{splits} signed splits, {landens} Landen identities")

    n = 35
    b = common_cutoff(n)
    x = 4*2*pow(3, -2, n) % n
    print(f"Real-small example: N={n}, b={b}, x={x}, y=4, "
          f"F_b(x)=F_b(y)={legendre_prefix(n, 4, b)}, F_b(0)=1")
    n = 1_338_943
    b = common_cutoff(n)
    for lam in range(2, 100):
        if fmpz(lam).jacobi(n) != -1 or gcd(1-lam, n) != 1:
            continue
        u = legendre_prefix(n, lam, b)
        v = legendre_prefix(n, pow(lam, -1, n), b)
        if gcd(u, n) == 1:
            print(f"Reciprocity: N={n}, b={b}, lambda={lam}, U={u}, V={v}, "
                  f"gcd(U+V,N)={gcd(u+v,n)}, gcd(U-V,N)={gcd(u-v,n)}")
            break


if __name__ == "__main__":
    check()
    check_catalecticants()
    check_stride_average()
