"""Check fixed-parameter Salié readings from both roots and unfactored public sums."""
from fractions import Fraction
from math import gcd, prod
from flint import arb, ctx, fmpz
from sympy import primerange

from riemann_group import unity_classes
from short_fixed_index import salie_error, salie_residues, split_short_salie


def quantize(z,epsilon,side):
    scale = epsilon.denominator
    v = int((z*scale).mid().floor().unique_fmpz())+side
    # Integral values can coincide with a grid endpoint.
    if not abs(z-arb(v)/scale) < arb(1)/scale:
        v = int((z*scale).mid().round().unique_fmpz())
    return Fraction(v,scale)


def native(M):
    # Only the real part after division by G_M is needed.
    value = arb(0)
    for x in range(1,M):
        if gcd(x,M) == 1:
            angle = arb(2*((x+pow(x,-1,M)) % M))/M
            term = angle.cos_pi() if M%4 == 1 else angle.sin_pi()
            value += fmpz(x).jacobi(M)*term
    return value/arb(M).sqrt()


def main():
    checks = 0
    with ctx.workprec(192):
        for parts in ([3,5],[5,7],[3**2,5],[7,11]):
            n = prod(parts)
            s = next(h for h in unity_classes(parts) if 1 < h <= n//2)
            for ell in primerange(3,20):
                if n % ell:
                    M = n*ell
                    z = native(M)
                    ref = sum((arb(4*h)/M).cos_pi() for h in unity_classes([*parts,ell]))
                    assert z.overlaps(ref)
                    for side in (0,1):
                        reading = quantize(z,salie_error(ell),side)
                        assert s % ell in salie_residues(n,ell,reading)
                        checks += 1
    print("native fixed-parameter endpoint checks:",checks)
    parts = [2**61-1,2**89-1]
    n = prod(parts)
    primes = []
    damaged = 1
    def reader(M,epsilon):
        nonlocal damaged
        ell = M//n
        primes.append(ell)
        if len(primes)%5 == 0:
            damaged *= ell
            return Fraction(9)
        with ctx.workprec(4*M.bit_length()+128):
            z = sum((arb(4*h)/M).cos_pi() for h in unity_classes([*parts,ell]))
            return quantize(z,epsilon,len(primes)%2)
    d = split_short_salie(n,reader)
    assert d in parts and damaged**4 <= prod(primes)
    print("fixed Salié split:",n.bit_length(),len(primes),primes[-1],d)


if __name__ == "__main__":
    main()
