"""End-to-end list reconstruction with quantized reciprocal readings and damaged blocks."""
from fractions import Fraction
from math import gcd, prod

from flint import arb, ctx
from sympy import primerange

from riemann_group import unity_classes
from short_fixed_index import mixed_residues, requested_error, split_short


def value(parts, ell, epsilon, direction):
    n = prod(parts)
    M = n*ell
    with ctx.workprec(4*M.bit_length()+128):
        total = sum(1/(arb(abs(M-2*h))/(2*M)).sin_pi()**2 for h in unity_classes([*parts,ell]))
        scale = epsilon.denominator
        nearest = (scale/total).mid().floor().unique_fmpz()
        y = Fraction(int(nearest)+direction,scale)
        assert abs(1/total-arb(y.numerator)/y.denominator) < arb(1)/scale
        return y


def local():
    checked = 0
    counts = [0]*5
    for parts in ([3,5],[5,7],[7,11],[13,17],[23**2,19],[101,103]):
        n = prod(parts)
        root = next(h for h in unity_classes(parts) if 1 < h < n//2+1)
        for ell in primerange(3,126):
            if n % ell == 0:
                continue
            for direction in (0,1):
                y = value(parts,ell,requested_error(ell),direction)
                residues = mixed_residues(n,ell,y)
                assert root % ell in residues
                counts[len(residues)] += 1
                checked += 1
    print("local endpoint readings, list-size histogram:", checked, counts)


def split(parts,damage):
    n = prod(parts)
    root = next(h for h in unity_classes(parts) if 1 < h < n//2+1)
    primes = []
    wrong_product = 1
    def reader(M,epsilon):
        nonlocal wrong_product
        ell = M//n
        assert M == n*ell and epsilon == requested_error(ell)
        primes.append(ell)
        if damage and len(primes) % 5 == 0:
            wrong_product *= ell
            return Fraction(1)
        y = value(parts,ell,epsilon,len(primes)%2)
        if len(primes) in (1,7,12):
            assert root % ell in mixed_residues(n,ell,y)
        return y
    d = split_short(n,reader)
    assert 1 < d < n and n % d == 0 and primes and wrong_product**4 <= prod(primes)
    print("split bits, primes, largest padding, corrupted blocks, divisor:",n.bit_length(),
          len(primes),primes[-1],len(primes)//5 if damage else 0,d)


if __name__ == "__main__":
    local()
    split([1009,1013],False)
    split([10007**2,10009],True)
    split([2**61-1,2**89-1],True)
