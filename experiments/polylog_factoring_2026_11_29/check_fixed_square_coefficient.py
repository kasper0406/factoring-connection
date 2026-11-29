"""Independent controls for a fixed integer coefficient and its oracle reductions."""

from bisect import bisect_left
from fractions import Fraction
from itertools import accumulate, product
from math import gcd, isqrt, prod
from random import Random
from sympy import factorint, nextprime

from fixed_square_coefficient import (TrianglePadding, count_subsets, factor_from_coefficients,
                                      local_estimate, multiplier, split_monic, split_monic_hint)


def unity_roots(powers):
    n = prod(powers)
    roots = [0]
    for q in powers:
        term = (n//q)*pow(n//q, -1, q)
        roots = [(r+sign*term) % n for r in roots for sign in (1, -1)]
    return roots


def coefficient(n, a, roots):
    c = multiplier(n, a)
    xs = (2*a*h % n for h in roots)
    return c*sum((1 if x % 2 else -1)*(n-2*x) for x in xs if x <= n//2)


def triangle(x, n):
    x %= n
    return n-4*min(x, n-x)


def oracle(pad, powers, exhaustive=False):
    """Uses the supplied factorization. Alternate full allowed error on each read."""
    n, m, M = pad.n, pad.main, pad.modulus
    roots = unity_roots(powers)
    all_roots = unity_roots(powers+[q for _, q in pad.powers]) if exhaustive else None
    den = n*m
    inv_n, inv_m = pow(M//n, -1, n), pow(M//m, -1, m)
    calls = 0

    def read(modulus, a):
        nonlocal calls
        assert modulus == M
        c = multiplier(M, a)
        if exhaustive:
            value = coefficient(M, a, all_roots)
        else:
            alpha = a*inv_n % n
            d = a*inv_m % m
            points = [(alpha*h*m + d*n) % den for h in roots]
            # Distance to every half-integer exceeds all dummy displacements.
            assert all(min((2*v) % den, (-2*v) % den)*64*pad.scale > den for v in points)
            assert all(a % q == (M//q) % q for _, q in pad.powers[1:])
            value = Fraction(-(c*M << pad.t)*sum(triangle(v, den) for v in points), den)
            assert value.denominator == 1
        calls += 1
        return int(value) + (1 if calls % 2 else -1)*c*M
    return read


def meet_coefficient(n, a, powers):
    """Aggregate the integer weights of all roots via two sorted CRT lists."""
    terms = [2*a*(n//q)*pow(n//q, -1, q) % n for q in powers]
    def residues(group):
        xs = [0]
        for d in group:
            xs = [(x+b*d) % n for x in xs for b in (1,-1)]
        return xs
    left = residues(terms[:len(terms)//2])
    right = residues(terms[len(terms)//2:])
    total = 0
    for parity in (0,1):
        values = sorted(v for v in right if v % 2 == parity)
        sums = list(accumulate(values, initial=0))
        for u in left:
            cut = bisect_left(values, n-u)
            for lo,hi,wrap in ((0,cut,0), (cut,len(values),1)):
                sign = 1 if (u+parity-wrap) % 2 else -1
                total += sign*((hi-lo)*(n-2*(u-wrap*n))-2*(sums[hi]-sums[lo]))
    return multiplier(n, a)*total//2


def direct():
    checks = splits = 0
    for n in range(3, 154, 2):
        powers = [int(p**e) for p, e in factorint(n).items()]
        roots = unity_roots(powers)
        monic = [0]*n
        for x in range(1, n//2+1):
            j,s = divmod(x*x, n)
            monic[s] += (-1 if j % 2 else 1)*(n-2*x)
        for a in range(1, n):
            if gcd(a, n) != 1:
                continue
            c = multiplier(n, a)
            folded = sum((-1 if ((c*x*x-1)//n) % 2 else 1)*c*(n-2*x)
                         for x in range(1, n//2+1) if c*x*x % n == 1)
            s = 4*a*a % n
            assert folded == c*(-1 if s % 2 == 0 else 1)*monic[s]
            assert folded == coefficient(n, a, roots)
            assert -2*folded == c*sum(triangle(a*h, n) for h in roots)
            checks += 1
        if len(powers) == 2:
            a = pow(2, -1, n)
            assert split_monic(n, coefficient(n, a, roots) % n) in powers
            splits += 1
    p = int(nextprime(2**511 + 2**510 + 1234))
    q = int(nextprime(2**511 + 2**510 + 67890))
    n = p*q
    assert n.bit_length() == 1024
    c1 = coefficient(n, pow(2, -1, n), unity_roots([p, q]))
    assert split_monic(n, c1 % n) in (p, q)
    print("coefficient and triangle checks:", checks, "small monic splits:", splits,
          "large monic control bits:", n.bit_length())


def reductions():
    full = 0
    for n, powers in ((15, [3,5]), (45, [9,5]), (105, [3,5,7])):
        pad = TrianglePadding(n)
        read = oracle(pad, powers, exhaustive=True)
        roots = unity_roots(powers)
        for a, k in ((1, 0), (2, 1), (n-1, n-1), (4, n//2), (1, 2)):
            truth = sum(1 if 2*((a*h+k) % n) < n else -1 for h in roots)
            assert pad.wave(a, k, read) == truth
            full += 2
        if n == 15:
            assert pad.split(read) in powers
    checked = 0
    for n in (15, 45, 105, 315, 385):
        pad = TrianglePadding(n)
        powers = [int(p**e) for p, e in factorint(n).items()]
        roots = unity_roots(powers)
        read = oracle(pad, powers)
        for L in sorted({0, 1, n//2, n-1, *roots, *(r-1 for r in roots)}):
            for a in (1, 2):
                truth = n*sum(a*h % n <= L for h in roots)-len(roots)*L
                assert pad.discrepancy(L, read, a) == truth
                checked += 1
    for n in (1, 2, 1024, 243, 2**3*3**3*5**2*7*11):
        def reader(pad):
            return oracle(pad, [int(p**e) for p,e in factorint(pad.n).items()])
        assert factor_from_coefficients(n, reader) == factorint(n)
    print("independently enumerated noisy padded reads:", full,
          "(plus full n=15 decoder); discrepancy endpoints:", checked)


def subset_controls():
    rng = Random(359)
    checks = 0
    for weights in ([1], [1,1,1,1], [2,4,8], [2,5,5,9], [3,3,5,8,13],
                    [rng.randrange(1,20) for _ in range(8)], [2**127+1, 2**130+5, 7]):
        totals = [sum(w*b for w,b in zip(weights, bits)) for bits in product((0,1), repeat=len(weights))]
        targets = range(sum(weights)+1) if sum(weights) < 1000 else set(totals+[6])
        for target in targets:
            result = count_subsets(weights, target,
                                   lambda pad, parts: oracle(pad, [q for _,q in parts]))
            assert result == totals.count(target)
            checks += 1
    def full_reader(pad, parts):
        powers = [q for _,q in [*parts,*pad.powers]]
        def read(n, a):
            return meet_coefficient(n, a, powers)-multiplier(n, a)*n
        return read
    for weights, target in (([1,1], 1), ([1,2], 0), ([1,3], 2)):
        assert count_subsets(weights, target, full_reader) == sum(
            sum(w*b for w,b in zip(weights,bits)) == target for bits in product((0,1),repeat=2))
    print("single-read exact subset counts:", checks, "meet-in-the-middle subset cases:", 3)


def sampling_variances():
    import numpy as np
    for p,q in ((17,19),(53,59),(101,109),(251,257)):
        n = p*q
        vals = [0]*n
        for x in range(1, n//2+1):
            j,r = divmod(x*x,n)
            vals[r] += (-1 if j%2 else 1)*(n-2*x)
        energy = sum(v*v for v in vals)
        unit_energy = sum(v*v for r,v in enumerate(vals) if gcd(r,n)==1)
        lower = Fraction(n*n,4)*(Fraction(2*n,3)-4*(p+q-1))
        assert energy >= unit_energy >= lower
        indices = np.arange(n)
        phases = np.pi*(2*indices+1)/n
        values = n*np.fft.ifft(np.array(vals)*np.exp(1j*np.pi*indices/n))
        for s in (1, 4, n//2):
            y = (values*np.exp(-1j*s*phases)).real
            mirror = 0
            for i,v in enumerate(vals):
                j = (2*s-i) % n
                mirror += (-1 if ((i+j-2*s)//n) % 2 else 1)*v*vals[j]
            exact = Fraction(energy+mirror, 2)-vals[s]**2
            assert abs(y.mean()-vals[s]) < 1.e-5
            assert abs(y.var()-float(exact)) < 1.e-9*energy
            optimal = np.abs(y).mean()**2 - vals[s]**2
            assert 0 < optimal <= float(exact)*(1+1.e-9)
            if s == 1:
                print("real variance / n^3, uniform and optimal:", n,
                      round(float(exact)/n**3,6), round(float(optimal)/n**3,6))


def weak_signal():
    import numpy as np
    for p,q in ((37,43), (101,109), (257,263)):
        n = p*q
        h = next(v for v in unity_roots([p,q]) if v not in (1,n-1))
        target = np.array([triangle(h*a,n)/n for a in range(n)])
        for gain in (0.125, 0.25, 0.5):
            # Known-root control with every value driven toward zero by 1-gain.
            prediction = np.sign(target)*np.maximum(0,np.abs(target)-(1-gain))
            assert np.max(np.abs(target-prediction)) <= 1-gain+1.e-12
            spectrum = np.abs(np.fft.fft(prediction))/n
            assert spectrum[h] >= gain**2/8
            strongest = int(np.argmax(spectrum[1:]))+1
            assert gcd(strongest-1,n) in (p,q)
    print("weak-estimate frequency controls:", 9)


def local():
    splits = estimates = 0
    for n, units in ((77, range(1,77)), (101*109, [1, 2, 25, 1234, 3271])):
        powers = [int(p**e) for p,e in factorint(n).items()]
        assert len(powers) == 2
        roots = unity_roots(powers)
        for a in units:
            if gcd(n, a) > 1:
                continue
            d, estimate = local_estimate(n, a)
            if d:
                assert d in powers
                splits += 1
            else:
                exact = Fraction(-coefficient(n, a, roots), multiplier(n, a)*n)
                assert abs(exact-estimate) <= 1-Fraction(4*max(1,isqrt(n)//8), n)
                estimates += 1
    n = 1009*1013
    c = coefficient(n, pow(2, -1, n), unity_roots([1009,1013]))
    width = isqrt(n)//8
    for stride in (1, 16, 1024, 32768):
        offset = stride*(width//3)
        assert split_monic_hint(n, c-offset, c+stride*width-offset, c % stride, stride) in (1009,1013)
    assert split_monic_hint(n, 0, 2*n, c % 32768, 32768) in (1009,1013)
    assert split_monic_hint(n, 5, 4) is None
    print("native local evaluator splits:", splits, "certified estimates:", estimates)


if __name__ == "__main__":
    direct()
    reductions()
    subset_controls()
    sampling_variances()
    weak_signal()
    local()
