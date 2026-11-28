"""Verify resultant divisibility and exact preimage searches on native and planted cases."""
import argparse
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt
from random import Random

from flint import fmpz, fmpz_mat, fmpz_poly
from sympy import nextprime, prevprime, primerange

from quadratic_transfer_forms import normal_form, quad_change, remove_switch
from shanks_edge_windows import binary_representative, faces, linear_part, sample_split_prime, window_trial
from shanks_rational_windows import covering_window, cubic_targets, global_gap, modular_fraction, primitive_points
from shanks_transfer_preimages import (
    bounded_preimages, dual_basis, dual_square, eval_form, resultant, roots_enclosed, select_transfer,
    squarefree_preimages, sublevel_cover, transfer_basis, transfer_preimages, valid_transfer,
)


def sharp_pair(n, d, k, r=0, target=0):
    # In the x=X-rY chart the first form minus target*G is n*x^(k-1)*Y^(d-k+1).
    x = fmpz_poly([-r, 1])
    g = (x-n)**k*(x-1)**(d-k)
    f = n*x**(k-1)+target*g
    return tuple(int(f[i]) for i in range(d+1)), tuple(int(g[i]) for i in range(d+1))


def check_resultants():
    rng = Random(301297)
    tested = 0
    for n in (35, 77, 143, 899):
        for d in range(2, 6):
            for k in range(1, d+1):
                r, target = rng.randrange(n), rng.randrange(n)
                f, g = sharp_pair(n, d, k, r, target)
                assert valid_transfer(n, r, target, f, g, k)
                assert abs(resultant(f, g)) == n**(d+k*(k-1))
                basis = transfer_basis(n, r, target, d, k)
                assert abs(int(fmpz_mat(basis).det())) == n**(d+1+k*k)
                for _ in range(5):
                    mult = [rng.randrange(-4, 5) for _ in basis]
                    row = [sum(x*y for x, y in zip(col, mult)) for col in zip(*basis)]
                    f, g = row[:d+1], row[d+1:]
                    assert valid_transfer(n, r, target, f, g, k)
                    assert resultant(f, g) % n**(d+k*(k-1)) == 0
                    tested += 1
    # Test the pointwise characterization separately, with both hidden components.
    patterns = 0
    n, p, q, d, k, r, target = 15, 3, 5, 2, 2, 2, 4
    basis = transfer_basis(n, r, target, d, k)
    for j in range(6):
        row = [sum(col) for col in zip(*basis)]
        for extra in (0, 1, 3, 5, 15, 45, 75, 225):
            vals = row[:]
            vals[j] += extra
            f, g = vals[:3], vals[3:]
            valid = True
            for ell, other in ((p, q), (q, p)):
                for h in range(4):
                    for z in range(15):
                        s = r*h+ell*z
                        u, v = eval_form(f, s, h), eval_form(g, s, h)
                        valid &= u % ell**k == v % ell**k == (u-target*v) % other == 0
            assert bool(valid) == valid_transfer(n, r, target, f, g, k)
            patterns += 1
    print("sharp resultants and lattice determinants", 56, "random combinations", tested,
          "pointwise checks", patterns)


def check_content():
    rng = Random(90331)
    counts = Counter()
    for p, q in ((5, 7), (7, 11), (11, 13)):
        n = p*q
        for degree in (2, 3, 4):
            for order in range(1, degree+1):
                r, target = rng.randrange(n), rng.randrange(n)
                basis = transfer_basis(n, r, target, degree, order)
                for j in range(5):
                    mult = [rng.randrange(-4, 5) for _ in basis]
                    row = [sum(x*y for x, y in zip(col, mult)) for col in zip(*basis)]
                    f, g = row[:degree+1], row[degree+1:]
                    res = abs(resultant(f, g))
                    if not res:
                        continue
                    mu = res//n**(degree+order*(order-1))
                    for v in range(1, 13):
                        for u in range(-21, 22):
                            ell = gcd(n, u-r*v)
                            if gcd(u, v) != 1 or ell not in (p, q):
                                continue
                            x, y = eval_form(f, u, v), eval_form(g, u, v)
                            content = gcd(x, y)
                            assert content % ell**order == 0
                            if ((x-target*y)//content) % (n//ell):
                                counts['lost_other_prime'] += 1
                            else:
                                extra = content//ell**order
                                assert mu % extra == 0
                                counts['retained'] += 1
                                counts['extra_content'] += extra > 1
                                counts['extra_input_prime'] += extra % ell == 0
                                counts['extra_other_prime'] += extra % (n//ell) == 0
    print("primitive normalization", dict(counts))


def check_normal_forms():
    rng = Random(21183)
    counts = Counter()
    for name, f, g in (('squares', (0,0,1), (1,0,0)), ('sum', (1,0,1), (0,1,0)),
                       ('difference', (-1,0,1), (0,1,0))):
        for _ in range(40):
            e, h = (1, 0), (0, 1)
            for _ in range(7):
                k = rng.randrange(-50, 51)
                e, h = h, (e[0]+k*h[0], e[1]+k*h[1])
            f0, g0 = quad_change(f, e, h), quad_change(g, e, h)
            k = rng.randrange(-100, 101)
            f0, g0 = g0, tuple(a+k*b for a,b in zip(f0,g0))
            assert normal_form(f0, g0)[0] == name
            n, r, target = 143, 26, 19
            F = tuple(n*a+target*b for a,b in zip(f0,g0))
            assert remove_switch(n, r, target, F, g0, 1) == (f0, g0)
            F, G = (quad_change(poly, (1,0), (-r,n)) for poly in (f0,g0))
            assert remove_switch(n, r, target, F, G, 2) == (f0, g0)
            assert abs(resultant(F, G)) == n**4
            counts[name] += 1
    print("unit resultant normal forms", dict(counts))


def brute(n, r, f, g, center, width, height, cap):
    found = {}
    # The test forms containing X^d bound the input numerator; a general search
    # below additionally checks that each decoded point satisfies the exact bounds.
    for h in range(1, cap+1):
        for s in range(-180, 181):
            divisor = gcd(n, s-r*h)
            if gcd(s, h) != 1 or not 1 < divisor < n:
                continue
            x, y = eval_form(f, s, h), eval_form(g, s, h)
            if abs(x-center*y) <= width and abs(y) <= height:
                found[Fraction(s, h)] = divisor
    return found


def check_decoder():
    rng = Random(39097)
    nonempty = 0
    for i in range(48):
        n = (35, 77, 143)[i % 3]
        d = 2+(i % 2)
        f = tuple(rng.randrange(-3, 4) for _ in range(d+1))
        g = (0,)*d+(1,)
        if not f[0]:
            f = (1, *f[1:])
        center = Fraction(rng.randrange(-15, 16), rng.randrange(1, 7))
        u, v = rng.randrange(2, 110), rng.randrange(2, 550)
        r, cap = rng.randrange(n), rng.randrange(5, 14)
        answer = bounded_preimages(n, r, f, g, center, u, v, denominator_cap=cap)
        expected = brute(n, r, f, g, center, u, v, cap)
        assert answer.hits == expected
        nonempty += bool(expected)
    # Constant inequalities, a common endpoint, an isolated point and roots at infinity.
    assert not sublevel_cover(((2, 0), (0, 1)), (1, 2), Fraction(1, 31))
    singleton = sublevel_cover(((0, 0, 1), (-2, 0, 1)), (1, 1), Fraction(1, 100))
    assert all(any(a <= z <= b for a, b in singleton) for z in (-1, 1))
    assert roots_enclosed((4, -4, 1), Fraction(1, 100))[0] == (2, 2)
    print("preimage/reference comparisons", 48, "nonempty", nonempty)


def make_plant(n, p, degree, order):
    h = isqrt(isqrt(n))//5+7
    s = 3*h//5+11
    while gcd(s, h) > 1:
        s += 1
    q = n//p
    r = s*pow(h, -1, p) % p + p*(q//3)
    target = isqrt(n)
    f, g = select_transfer(n, r, target, degree, order)
    x, y = eval_form(f, s, h)//p**order, eval_form(g, s, h)//p**order
    assert y and gcd(n, s-r*h) == p
    bound = 1 << abs(y).bit_length()
    # A rounded image direction with only its bounding dyadic height disclosed.
    area = isqrt(n) if degree == 2 else int(fmpz(n**5).root(12))
    width = Fraction(area, bound)
    grid = -((-bound)//width)
    center = Fraction((Fraction(x, y)*grid)//1, grid)
    assert abs(x-center*y) <= width
    answer = transfer_preimages(n, r, target, f, g, order, center, width, bound)
    assert answer.hits[Fraction(s, h)] == p
    print("planted", n.bit_length(), degree, order, "denominator", h,
          "bands", answer.bands, "windows", answer.windows, "max area", int(answer.max_area),
          flush=True)


def calibrated_square(p, q):
    n = p*q
    size = max(1, isqrt(isqrt(isqrt(n)))//3)
    alpha = Fraction(752819, 13009)
    h = max(1, size-7)
    s = (alpha*h)//1+size//3
    while gcd(s, h) != 1:
        s += 1
    r = s*pow(h, -1, p) % p + p*(q//5)
    direct, data = dual_square(n, r, alpha, size, size)
    assert not direct
    target, f, g, w, v = data
    assert abs(resultant(f, g)) == n**4
    ans = transfer_preimages(n, r, target, f, g, 2, 0, w, v, primitive=True)
    assert ans.hits[Fraction(s, h)] == p
    print("dual square", n.bit_length(), "source area", size**2, "max decoded area",
          int(ans.max_area), "bands", ans.bands, "windows", ans.windows, flush=True)


def reverse_reference(n, primes, r, target, f, g, side):
    counts = Counter()
    lifts = set()
    for p, q in (primes, primes[::-1]):
        for z in primitive_points(q, target, 0, side, side):
            counts['output_points'] += 1
            a, b = z.as_integer_ratio()
            coefficients = [b*x-a*y for x, y in zip(f, g)]
            counts['inverse_at_infinity'] += coefficients[-1] == 0
            poly = fmpz_poly(coefficients)
            for fact, _ in poly.factor()[1]:
                if fact.degree() == 1:
                    root = Fraction(-int(fact[0]), int(fact[1]))
                    counts['rational_inverse'] += 1
                    if gcd(n, root.numerator-r*root.denominator) == p:
                        lifts.add(root)
    return counts, lifts


def check_residual_branches():
    p, q = 101, 149
    n, r = p*q, 9
    for auxiliary in ((7,), (7,11), (int(nextprime(2**61)),)):
        mu = 1
        for l in auxiliary:
            mu *= l
        # The residual map is (XY, X^2 + mu Y^2) on (s-r*h, n*h).
        f = (-n*r, n, 0)
        g = (r*r+mu*n*n, -2*r, 1)
        assert abs(resultant(f,g)) == n**4*mu
        for m in {1, auxiliary[0], mu}:
            s = r+p*m
            x, y = eval_form(f,s,1), eval_form(g,s,1)
            content = gcd(x,y)
            assert content == p*p*m
            z = Fraction(x,y)
            v = 1 << (abs(y)//content).bit_length()
            w = Fraction(isqrt(n),v)
            # Use a rounded image coordinate and leave the input denominator unrestricted.
            grid = -((-v)//w)
            center = Fraction((z*grid)//1,grid)
            direct, hits = squarefree_preimages(n,r,0,f,g,2,center,w,v,auxiliary)
            assert direct in (p,q) or hits[Fraction(s)] == p
    # The common projective direction is infinity at 7 and finite at 11.
    f = (-n*r, n, 0)
    g = (7*r*r+11*n*n, -14*r, 7)
    h, s = 7, 7*r+11*p
    x, y = eval_form(f,s,h), eval_form(g,s,h)
    content = gcd(x,y)
    assert content == 77*p*p
    target_image = Fraction(x,y)
    direct, hits = squarefree_preimages(n,r,0,f,g,2,target_image,Fraction(1,abs(y)),abs(y)//content,(7,11))
    assert direct in (p,q) or hits[Fraction(s,h)] == p
    print("squarefree residual modes checked through a 62-bit auxiliary prime")


def small_residual_factors(mu, n):
    if gcd(mu,n) != 1:
        return None
    out = []
    for prime in primerange(2, n.bit_length()**2+1):
        if mu % prime == 0:
            mu //= prime
            if mu % prime == 0:
                return None
            out.append(prime)
    if mu > 1:
        if not fmpz(mu).is_prime():
            return None
        out.append(mu)
    return out if 2**len(out) <= n.bit_length() else None


def native(size, bit_sizes, residuals=False, baseline=False):
    rng = Random(940999)
    for bits in bit_sizes:
        counts = Counter()
        canonical = Counter()
        first = {}
        successful_inputs = set()
        edge_hits = set()
        for j in range(size):
            low = 1 << (bits//2-1)
            top = 2*low-min(100, low//8)
            p, q = (int(nextprime(rng.randrange(low, top))) for _ in range(2))
            while q == p:
                q = int(nextprime(rng.randrange(low, top)))
            assert p != q and fmpz(p).is_prime() and fmpz(q).is_prime()
            n = p*q
            t = (n**5-3)//2
            m, root, _ = sample_split_prime(n, t, Random(81173+n))
            a, b, ideal = binary_representative(t, m, root)
            if baseline and window_trial(n, list(faces(linear_part(ideal))), isqrt(isqrt(n))):
                edge_hits.add(n)
            targets = list(cubic_targets(m, a, b))
            residues = [modular_fraction(center, n) for _, _, center in targets]
            for _, value, _ in targets:
                counts['cubic_coefficient_factor'] += 1 < gcd(n, modular_fraction(value,n)) < n
            side = isqrt(2*isqrt(n)+2)+1
            for i, r in enumerate(residues):
                target = residues[(i+1) % 3]
                counts['output_cert'] += global_gap(n, target, 0, side)
                for order in (1, 2):
                    f, g = select_transfer(n, r, target, 2, order)
                    answer = transfer_preimages(n, r, target, f, g, order, 0, side, side)
                    oracle, lifts = reverse_reference(n, (p,q), r, target, f, g, side)
                    counts.update(oracle)
                    counts['with_primitive_lift'] += bool(lifts)
                    counts['searched'] += 1
                    counts['nonempty'] += bool(answer.hits)
                    if answer.hits:
                        successful_inputs.add(n)
                    if residuals:
                        mu = abs(resultant(f,g))//n**(2+order*(order-1))
                        factors = small_residual_factors(mu,n)
                        if factors is not None:
                            direct, decoded = squarefree_preimages(n,r,target,f,g,order,0,side,side,factors)
                            counts['residual_covered'] += 1
                            counts['residual_split'] += direct is not None or bool(decoded)
                            if direct or decoded:
                                successful_inputs.add(n)
                            counts['extra_over_raw'] += not answer.hits and (direct is not None or bool(decoded))
                            if direct is None:
                                assert set(decoded) == lifts
                            if (direct or decoded) and not answer.hits and 'extra' not in first:
                                z = next(iter(decoded),None)
                                first['extra'] = (n,i,order,str(z),direct or decoded[z],mu)
                    if answer.hits and 'reduced' not in first:
                        z = next(iter(answer.hits))
                        first['reduced'] = (n, i, order, str(z), answer.hits[z])
                    counts['windows'] += answer.windows
                    counts['bands'] += answer.bands
                    res = abs(resultant(f, g))
                    while res % n == 0:
                        res //= n
                    counts['resultant_split'] += 1 < gcd(res, n) < n
                factor, data = dual_basis(n, r, 0, 1, 1)
                if factor:
                    canonical['row_factor'] += 1
                    continue
                tau, rows, _ = data
                (a0, b0), (a1, b1) = rows
                src_x, src_y = (a0,a1), (b0,b1)
                # All three models have u^2+v^2 <= sqrt(5)*side on the output square.
                limit = isqrt(3*side)+1
                dual_hits = covering_window(n, tau, 0, limit, limit)
                for name, F, G in (('squares',(0,0,1),(1,0,0)), ('sum',(1,0,1),(0,1,0)),
                                   ('difference',(-1,0,1),(0,1,0))):
                    numerator = eval_form(F, tau, 1)
                    denominator = eval_form(G, tau, 1)
                    common = gcd(n, denominator)
                    if common != 1:
                        canonical['denominator_factor' if common < n else 'at_infinity'] += 1
                        continue
                    dest = numerator*pow(denominator, -1, n) % n
                    f, g = quad_change(F, src_x, src_y), quad_change(G, src_x, src_y)
                    assert abs(resultant(f,g)) == n**4
                    canonical['certified'] += global_gap(n, dest, 0, side)
                    oracle, lifts = reverse_reference(n, (p,q), r, dest, f, g, side)
                    canonical.update(oracle)
                    canonical[name+'_runs'] += 1
                    canonical[name+'_hits'] += bool(lifts)
                    found = set()
                    for z, ell in dual_hits.items():
                        u0, v0 = z.as_integer_ratio()
                        x, y = eval_form(F,u0,v0), eval_form(G,u0,v0)
                        if max(abs(x),abs(y)) > side:
                            continue
                        source = Fraction(b1*u0-b0*v0, -a1*u0+a0*v0)
                        assert gcd(n, source.numerator-r*source.denominator) == n//ell
                        found.add(source)
                    assert found == lifts
                    if found:
                        successful_inputs.add(n)
                    if found and name not in first:
                        z = min(found)
                        first[name] = (n, i, str(z), gcd(n, z.numerator-r*z.denominator))
        counts['inputs_split_by_decoders'] = len(successful_inputs)
        if baseline:
            counts['previous_edges'] = len(edge_hits)
            counts['extra_inputs_over_edges'] = len(successful_inputs-edge_hits)
            print("new to edge comparison", bits, sorted(successful_inputs-edge_hits), flush=True)
        print("native", bits, size, dict(counts), flush=True)
        print("canonical", bits, size, dict(canonical), flush=True)
        if first:
            print("first native hits", bits, first, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--native', type=int, default=0, metavar='INPUTS_PER_SIZE')
    parser.add_argument('--scale', action='store_true')
    parser.add_argument('--residuals', action='store_true')
    parser.add_argument('--baseline', action='store_true')
    parser.add_argument('--bits', nargs='+', type=int, default=(32, 48, 64, 96))
    args = parser.parse_args()
    check_resultants()
    check_decoder()
    check_content()
    check_normal_forms()
    check_residual_branches()
    for bits in ((24, 40, 64) if args.scale else (24,)):
        p, q = int(nextprime(2**(bits-1)+1337)), int(prevprime(2**bits-7189))
        assert fmpz(p).is_prime() and fmpz(q).is_prime()
        for degree, order in ((2, 1), (2, 2), (3, 2)):
            make_plant(p*q, p, degree, order)
        calibrated_square(p, q)
    if args.native:
        native(args.native, args.bits, args.residuals, args.baseline)
