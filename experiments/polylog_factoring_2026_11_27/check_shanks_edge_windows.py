"""Check finite edge counts, certified short windows and the binary exception argument."""
import argparse
from math import gcd, isqrt
from random import Random

from flint import fmpz
from sympy import nextprime, prevprime, primerange

from check_promised_cubic_norms import multiply
from shanks_determinant_flags import positive_vertices, row_hnf
from shanks_edge_windows import (binary_representative, certified_edge, certify_binary_minimum,
                                 experiment, faces, generator_matches, linear_part, linear_quotient,
                                 oracle_positions, progression_hit, sample_split_prime,
                                 select_certified_prime_edge, windows)
from shanks_auxiliary_powers import auxiliary_powers
from shanks_class_minimum import class_minimum
from shanks_principal_generator import root_ideal
from shanks_small_class_ideals import ideal_basis, scale_product, scaled_inverse
from shanks_small_norm_search import norm


def full_points(h, c, d):
    points = set()
    low = d+1
    for k in range(1, d//gcd(c, d)+1):
        y = (k*c-1)%d+1
        if y < low:
            points.add((h*k, y))
            low = y
    return points


def check_count():
    cases = incidence = 0
    for index in range(1, 64):
        represented = {}
        for x in range(1, index):
            for b in range(1, (index-1)//x+1):
                remaining = index-x*b
                for a in range(1, isqrt(remaining)+1):
                    if remaining % a:
                        continue
                    for aa in {a, remaining//a}:
                        y = remaining//aa
                        lattice = tuple(row_hnf([(x, y), (aa, -b)]))
                        represented.setdefault(lattice, set()).add((x, y))
        for h in range(1, index+1):
            if index % h:
                continue
            d = index//h
            for c in range(d):
                lattice = ((h, c), (0, d))
                brute = full_points(h, c, d)
                generated = represented.get(lattice, set())
                if len(brute) == 1:
                    assert c == 0 or d % c == 0
                    assert generated <= brute
                else:
                    assert generated == brute
                assert positive_vertices(lattice) <= brute
                cases += 1
                incidence += len(brute)
    print(f"{cases} fixed-index lattices and {incidence} full-chain points checked.")


def check_windows():
    rng = Random(12084)
    checked = 0
    for p, q in ((7, 11), (101, 127), (281, 421)):
        n = p*q
        for _ in range(170):
            start = rng.randrange(-3*n, 3*n)
            step = rng.randrange(-2*n, 2*n)
            scale = n**rng.randrange(3)
            left = rng.randrange(-100, 200)
            right = left+rng.randrange(101)
            got = progression_hit(n, scale*start, scale*step, left, right)
            a, b = start, step
            if a or b:
                while a % n == b % n == 0:
                    a, b = a//n, b//n
            expected = any(1 < gcd(a+b*j, n) < n for j in range(left, right+1))
            if got and got[1] is None:
                assert got[0] == gcd(b, n)
            else:
                assert bool(got) == expected
                if got:
                    assert gcd(a+b*got[1], n) == got[0] and left <= got[1] <= right
            checked += 1
    for k in (126, 254):
        p = int(nextprime(2**(k//2)+12345))
        q = int(nextprime(2**(k//2+1)-54321))
        n = p*q
        radius = isqrt(isqrt(n))//16
        left = -n**2+153
        hidden = left+radius//2
        step = -1234567
        start = p*(n+41)-step*hidden
        got = progression_hit(n, start, step, left, left+2*radius, direct_limit=0)
        assert got == (p, hidden)
        # Pin both root residues outside the same window.
        miss = (-step*(left+3*radius)) % n
        assert progression_hit(n, miss, step, left, left+2*radius, direct_limit=0) is None
        print(f"{n.bit_length()}-bit input: lattice search checked hit and miss in a {2*radius+1}-point block.")
    print(f"{checked} signed and scaled progression windows checked.")


def check_local_certificate():
    checked = 0
    rng = Random(741)
    for n, p in ((35, 5), (143, 11), (899, 29), (70747, 263)):
        for _ in range(32):
            d = rng.randrange(2, 350)
            r = rng.randrange(d)
            for face in faces([(d, 0), (-r, 1)]):
                if face.length <= 400:
                    direct = any(1 < gcd(n, a+j*b) < n for a, b in face.forms()
                                 for j in range(face.length+1))
                    assert direct == any(True for _ in oracle_positions(n, p, face))
                if certified_edge(n, [face]):
                    assert any(True for _ in oracle_positions(n, p, face))
                for H in (0, 1, 7, 251):
                    included = {j for lo, hi in windows(face.length, H) for j in range(lo, hi+1)}
                    expected = {j for j in range(face.length+1)
                                if min(j, face.length-j, abs(j-face.length//2))<=H}
                    assert included == expected
                checked += 1
    print(f"{checked} certificate and merged-window cases checked.")


def check_planes():
    # z=h+s+s*theta+v*sigma(theta), with sigma(theta)=t+2+t*theta-theta^2.
    for t in (17, 206, 1001):
        theta = (0, 1, 0)
        one_plus = (1, 1, 0)
        for h in range(-3, 4):
            for s in range(-3, 4):
                for v in range(-3, 4):
                    z = [h+s+(t+2)*v, s+t*v, -v]
                    if v == 0:
                        assert z == [h+s, s, 0]
                    if s == 0:
                        assert multiply(theta, z, t) == [-v, h-v, 0]
                    if h == 0:
                        assert multiply(theta, z, t) == multiply(one_plus, [-v, s, 0], t)
                    if h*s*v:
                        assert 8*abs(norm(t, h+s, s, v)) >= t*t*abs(h*s*v)
    print("Binary-plane identities and nonzero-triple norm inequalities checked.")


def check_binary_search():
    rng = Random(20261128)
    checks = 0
    for n in (35, 143, 70747, 33898313, 2149846243):
        t = (n**5-3)//2
        m, r, _ = sample_split_prime(n, t, rng)
        inverse = scaled_inverse(t, ideal_basis(root_ideal(m, r)))
        for j in range(-3, 4):
            a, b = -r+j*m, 1
            ideal = linear_quotient(t, m, r, a, b)
            assert ideal == scale_product(t, inverse, (a, b, 0), m)
            assert generator_matches(t, ideal, m, r, (a, b))
            checks += 1
        assert certified_edge(n, list(faces(linear_part(linear_quotient(t, m, r, -r, 1)))))
    for n, expected in ((35, False), (143, True), (70747, True)):
        t = (n**5-3)//2
        _, _, m, r = next(auxiliary_powers(n, t, primerange(5, 258)))
        a, b, ideal = binary_representative(t, m, r)
        _, independent = class_minimum(t, scaled_inverse(t, root_ideal(m, r)))
        certified, boxes = certify_binary_minimum(t, m, r, abs(norm(t, a, b, 0)))
        assert certified == expected and ideal == independent
        if n == 143:
            assert boxes > 3
    n = 70747
    _, _, _, (face, start, step) = select_certified_prime_edge(n, Random(4682))
    assert gcd(step, n) == 1 and face.length >= 2*isqrt(n)+2
    print(f"{checks} complementary quotients, three independent minima, and a certified prime draw checked.")


def check_scale():
    for half_bits in (64, 128, 256, 512):
        p = int(nextprime(2**(half_bits-1)+1234567))
        q = int(prevprime(2**half_bits-7654321))
        assert fmpz(p).is_prime() and fmpz(q).is_prime()
        experiment(p*q, binary=True, certify_only=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scale", action="store_true", help="run the four larger native certificates")
    args = parser.parse_args()
    check_count()
    check_windows()
    check_local_certificate()
    check_planes()
    check_binary_search()
    if args.scale:
        check_scale()
