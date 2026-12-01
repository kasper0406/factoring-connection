"""Reproduce algebra checks, decoder controls and native cubic cohorts."""
import argparse
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt
from random import Random

from flint import fmpz
from sympy import integer_nthroot, nextprime, prevprime

from shanks_edge_windows import binary_representative, sample_split_prime
from shanks_rational_windows import (
    covering_window, cubic_targets, global_gap, modular_fraction, paired_window, primitive_points, shortest_transfer, single_window,
)
from shanks_small_norm_search import norm


def integral_range(center, width, h):
    return range(-((-center*h+width)//1), (center*h+width)//1+1)


def reference(n, r, center, width, height):
    hits = {}
    for h in range(1, height+1):
        for s in integral_range(center, width, h):
            g = gcd(n, s-r*h)
            if gcd(s, h) == 1 and 1 < g < n:
                hits[Fraction(s, h)] = g
    return hits


def algebra_checks():
    cases = 0
    for n in (35, 77, 143, 323, 899):
        t = (n**5-3)//2
        m, r, _ = sample_split_prime(n, t, Random(81173+n))
        for a, b in ((-r, 1), binary_representative(t, m, r)[:2]):
            f = norm(t, a, b, 0)
            v0, v1 = -b*b, a*a+t*a*b-(t+3)*b*b
            assert a*v1-b*v0 == f and f % m == 0 and gcd(b, m) == 1
            shift = -v1*pow(b, -1, m) % m
            assert (v0+shift*a) % m == (v1+shift*b) % m == 0
            for root, value, center in cubic_targets(m, a, b):
                rho, w = modular_fraction(root, n), modular_fraction(value, n)
                target = modular_fraction(center, n)
                for j in range(-3, 4):
                    x, y = (v0+shift*a)//m+j*a, (v1+shift*b)//m+j*b
                    lam = a*rho+b*(t*rho-rho*rho)
                    assert (m*(x+y*rho)-w*(lam+shift+m*j)) % n == 0
                    for k in (-2, 1, 3):
                        c = k*((v0+shift*a)//m)+j*a
                        d = k*((v1+shift*b)//m)+j*b
                        assert a*d-b*c == k*(f//m)
                        assert (b*(c+d*rho)-w*(d-k*target)) % n == 0
                        assert (a*(c+d*rho)-w*(c+k*rho*target)) % n == 0
                        s, h = y, k
                        assert (m*((a*s-f//m*h)+b*s*rho)-w*m*(s-target*h)) % n == 0
                        cases += 1
    print("algebra substitutions", cases)


def reciprocity_checks():
    checks = 0
    for p, q in ((101, 149), (1009, 1481), (10103, 13109)):
        assert fmpz(p).is_prime() and fmpz(q).is_prime()
        n = p*q
        m = isqrt(n)
        for h in range(1, 36):
            for k in range(1, 36):
                if gcd(h, k) != 1:
                    continue
                s = m*h-p*k
                v = m*k-q*h
                # T(s,h)/p = (-v,-k). Both formulas are over the integers.
                assert (m*s+(n-m*m)*h, s-m*h) == (-p*v, -p*k)
                a, b, c = h*k, -s*k-h*v, s*v
                assert c == (n-m*m)*a-m*b
                assert (b+2*m*a)**2-4*n*a*a == (s*k-v*h)**2
                checks += 1
    general = 0
    for n in (143, 899, 1147):
        for k in (-2, -1, 0, 1, 2, 3, 5):
            for f in (1, 2, 3, 5, 7):
                if gcd(f, n) != 1:
                    continue
                for d in range(20):
                    e, off = divmod(k*n-d*d, f)
                    if off:
                        continue
                    r = d*pow(f, -1, n) % n
                    assert (d*r+e) % n == (f*r-d) % n == 0
                    for a0, b0 in ((1, 0), (1, -7), (2, 3)):
                        a, b = a0*f, b0*f
                        c = e*a0-d*b0
                        assert (a*r*r+b*r+c) % n == 0
                        disc = b*b-4*a*c
                        assert (f*b+2*d*a)**2-f*f*disc == 4*k*n*a*a
                        general += 1
    print("general multiplier identities", general)
    tiny_transfers = 0
    for n in (35, 77, 143):
        for r in range(0, n, 13):
            alpha = Fraction(3*r+5, 11)
            _, best = shortest_transfer(n, r, alpha)
            radius = isqrt(best//1)+1
            for f in range(-radius, radius+1):
                for d in integral_range(alpha, radius, f):
                    if (d-r*f) % n:
                        continue
                    shift = alpha*alpha*f-2*alpha*d
                    for e in range(-((-shift+radius)//1), (shift+radius)//1+1):
                        if any((d, e, f)) and (e+r*r*f) % n == 0:
                            length = f*f+(d-alpha*f)**2+(e-shift)**2
                            assert length >= best
            tiny_transfers += 1
    print("exhaustive transfer minimum checks", tiny_transfers)
    for bits in (64, 128):
        p = int(nextprime(2**(bits-1)+1234567))
        q = int(prevprime(2**bits-7654321))
        n = p*q
        side = int(integer_nthroot(n, 6)[0])
        (d, e, f), length = shortest_transfer(n, isqrt(n), 0)
        assert length <= 1+isqrt(n)**2+(n-isqrt(n)**2)**2
        assert (d*d+e*f) % n == 0
        print("square-root phase", n.bit_length(), paired_window(n, isqrt(n), 0, side)[0])
    print("reciprocity and discriminant checks", checks)


def decoder_checks():
    p, q = 1009, 1481
    n = p*q
    rng = Random(701949)
    counts = Counter()
    for i in range(100):
        alpha = Fraction(rng.randrange(-500, 500), rng.randrange(1, 45))
        z = Fraction(alpha.numerator//alpha.denominator + rng.randrange(-2, 3), rng.randrange(1, 6))
        r = modular_fraction(z, p) + rng.randrange(q)*p
        u, h = rng.randrange(1, 4), rng.randrange(1, 6)
        exact = reference(n, r, alpha, u, h)
        assert covering_window(n, r, alpha, u, h) == exact
        oracle = {z for l in (p, q) for z in primitive_points(l, r, alpha, u, h)
                  if (z.numerator-r*z.denominator) % n}
        assert oracle == set(exact)
        counts['single_checked'] += 1
        counts['single_nonempty'] += bool(exact)
        bound = rng.randrange(2, 13)
        refs = reference(n, r, alpha, bound, bound)
        pair = set(refs.values()) == {p, q}
        status, factor, _ = paired_window(n, r, alpha, bound)
        if status != 'crowded':
            assert (status == 'split') == pair
        if factor:
            assert n % factor == 0
        counts['paired_'+status] += 1
        if global_gap(n, r, alpha, bound):
            for d in range(1, bound+1):
                assert all((s-r*d) % n for s in integral_range(alpha, bound, d))
    p, q = int(nextprime(2**23+1000)), int(prevprime(2**24-3000))
    n = p*q
    for i in range(32):
        alpha = Fraction(10**40+rng.randrange(10000), 13**19+rng.randrange(1000))
        width, height = Fraction(11, 2), 13
        h = rng.randrange(3, height+1)
        z = Fraction((alpha*h)//1+rng.randrange(-3, 4), h)
        r = modular_fraction(z, p)+p*rng.randrange(q) if i % 2 else rng.randrange(n)
        supposed = single_window(n, r, alpha, width, height)
        assert supposed == reference(n, r, alpha, width, height)
        counts['lll_reference'] += 1
        counts['lll_reference_nonempty'] += bool(supposed)
    # Distinct factors can share a rational center. This pair really has two
    # different reducing fractions and neither factor is passed to the decoder.
    alpha = Fraction(114987654321111, 184329)
    for bits in (64, 128):
        p = int(nextprime(2**(bits-1)+1234567))
        q = int(prevprime(2**bits-7654321))
        assert fmpz(p).is_prime() and fmpz(q).is_prime()
        n = p*q
        bound = int(integer_nthroot(n, 8)[0])//5
        h, s = bound-2, alpha*(bound-2)
        z = Fraction(s.numerator//s.denominator+bound//2, h)
        y = (modular_fraction(z, p)+37*p) % n
        assert single_window(n, y, alpha, bound, bound)[z] == p
        # A fractional width below one and an exponentially larger denominator.
        h = isqrt(p)+1
        z = Fraction((p+1)*h+1, h)
        alpha_thin = z + Fraction(1, 17*h*h)
        y = (modular_fraction(z, p)+37*p) % n
        assert single_window(n, y, alpha_thin, Fraction(20, h), h)[z] == p
        H = int(integer_nthroot(n, 6)[0])
        for attempt in range(32):
            def plant():
                den = rng.randrange(H//2, H)
                return Fraction((alpha*den)//1 + rng.randrange(-H, H), den)
            zp, zq = plant(), plant()
            rp, rq = modular_fraction(zp, p), modular_fraction(zq, q)
            r = rp + p*((rq-rp)*pow(p, -1, q) % q)
            status, g, slopes = paired_window(n, r, alpha, H)
            if status == 'split':
                assert g in (p, q) and set(slopes) == {zp, zq}
                assert {gcd(n, z.numerator-r*z.denominator) for z in slopes} == {p, q}
                break
        else:
            raise AssertionError("all planted instances were crowded")
        print("planted", n.bit_length(), "bits; single width/height", bound, "pair side", H,
              "pair attempts", attempt+1)
    print("small reference cases", dict(counts))


ORIGINAL = (2149846243, 2153043203, 2155139131, 2157708871, 2160218119, 2162868427)


def cohorts(controls, native):
    rng = Random(191043)
    for bits in (32, 48, 64, 96):
        ns = list(ORIGINAL) if bits == 32 else []
        oracle_factors = dict(zip(ORIGINAL, (32909, 33049, 33181, 33317, 33457, 33599)))
        while len(ns) < native:
            lo = 1 << (bits//2-1)
            p, q = (int(nextprime(rng.randrange(lo, 2*lo-128))) for _ in range(2))
            if p != q:
                ns.append(p*q)
                oracle_factors[p*q] = p
        counts = Counter()
        smallest_ratio = None
        for n in ns[:native]:
            t = (n**5-3)//2
            m, r, _ = sample_split_prime(n, t, Random(81173+n))
            a, b, _ = binary_representative(t, m, r)
            H = int(integer_nthroot(n, 6)[0])
            h1 = int(integer_nthroot(n, 8)[0])
            big = isqrt(2*isqrt(n)+2)+1
            for _, value, center in cubic_targets(m, a, b):
                w = gcd(n, modular_fraction(value, n))
                if w != 1:
                    counts['direct_factor' if w < n else 'whole_reading'] += 1
                    continue
                target = modular_fraction(center, n)
                for label, alpha in (('zero', Fraction(0)), ('cubic', center)):
                    counts[label+'_large_cert'] += global_gap(n, target, alpha, big)
                    _, transfer_norm = shortest_transfer(n, target, alpha)
                    counts[label+'_short_transfer'] += transfer_norm <= 9*n
                    ratio = transfer_norm/n
                    if smallest_ratio is None or ratio < smallest_ratio:
                        smallest_ratio = ratio
                    status, _, _ = paired_window(n, target, alpha, H)
                    counts[label+'_pair_'+status] += 1
                    hits = covering_window(n, target, alpha, h1, h1)
                    counts[label+'_single'] += bool(hits)
                    p = oracle_factors[n]
                    assert n % p == 0
                    full = {z for l in (p, n//p)
                            for z in primitive_points(l, target, alpha, h1, h1)
                            if (z.numerator-target*z.denominator) % n}
                    assert set(hits) == full
                    counts[label+'_full_single_oracle'] += bool(full)
                for _ in range(controls):
                    status, _, _ = paired_window(n, rng.randrange(n), center, H)
                    counts['control_'+status] += 1
        if smallest_ratio is not None:
            counts['floor_min_transfer_length_over_sqrt_n'] = isqrt(smallest_ratio//1)
        print("native", bits, len(ns[:native]), dict(sorted(counts.items())), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cohort', action='store_true')
    parser.add_argument('--size', type=int, default=6)
    parser.add_argument('--controls', type=int, default=16)
    args = parser.parse_args()
    algebra_checks()
    reciprocity_checks()
    decoder_checks()
    if args.cohort:
        cohorts(args.controls, args.size)
