"""Compare binary spectra, circulant ranks and folded jets with dense computation."""
from functools import lru_cache
from math import comb, gcd, prod
from random import Random

from sympy import Poly, Symbol, cyclotomic_poly, factorint

from square_code import coordinate, factor_from_ranks, folded_jet, frequency, rank_from_factors


def folded(n, c):
    values = [0]*n
    for x in range(1, n//2+1):
        j,r = divmod(c*x*x, n)
        values[r] += (-1 if j % 2 else 1)*c*(n-2*x)
    return values


def remainder(a, b):
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length()-b.bit_length())
    return a


def binary_gcd(a, b):
    while b:
        a, b = b, remainder(a, b)
    return a


@lru_cache(None)
def cyclotomic_bits(m):
    x = Symbol('X')
    return sum((int(val) % 2) << i for i,val in
               enumerate(reversed(Poly(cyclotomic_poly(m,x), x).all_coeffs())))


def main():
    coords = spectra = ranks = jets = 0
    for n in range(3, 90, 2):
        fs = factorint(n)
        one = folded(n, 1)
        for c in (1, 3, 5, 7, 11, 15, 23, 101):
            if gcd(n,c) != 1:
                continue
            vals = folded(n, c)
            word = sum(((v-o) % 2) << i for i, (v,o) in enumerate(zip(vals, one)))
            for i in range(n):
                assert coordinate(n,c,i) == (word >> i) & 1
                m = n//gcd(n,i)
                assert remainder(word, cyclotomic_bits(m)) == frequency(n,c,i)
                coords += 1
                spectra += 1
            rank = n+1-binary_gcd(word, (1<<n)+1).bit_length()
            assert rank == rank_from_factors(n, c, fs)
            ranks += 1
            for length in sorted({1, 2, min(n-1,7), min(n-1,12)}):
                d, jet = folded_jet(n,c,length)
                if d:
                    assert n % d == 0 and 1 < d <= length
                    continue
                expected = [sum(v*comb(i,j)*(-1)**(i-j) for i,v in enumerate(vals) if i>=j) % n
                            for j in range(length)]
                assert jet == expected
                jets += 1
    cases = [{3:2,5:3}, {3:4,5:3,7:2,11:1,13:3,17:2,19:1,23:1},
             {37:7, 257:6, 65537:5}, {1009:7}, {7:2,11:1}]
    for fs in cases:
        n = prod(p**e for p,e in fs.items())
        calls = []
        def oracle(m, c):
            assert m == n
            calls.append(c)
            return rank_from_factors(m,c,fs)
        assert factor_from_ranks(n, oracle, Random(1469)) == fs
        print("original modulus rank control:", n.bit_length(), "bits,", len(calls), "reads")
    print("coordinate, spectral value, rank and jet checks:", coords, spectra, ranks, jets)


if __name__ == '__main__':
    main()
