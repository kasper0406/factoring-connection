"""Independent hull, exterior-product, and cubic-ideal fiber checks."""
from itertools import product
from math import gcd, isqrt
from random import Random

from flint import fmpz_mat

from check_cubic_partial_orders import sigma
from check_promised_cubic_norms import multiply
from shanks_determinant_flags import (flag_candidates, linear_part, positive_vertices,
                                     readings, root_description, row_hnf, split_product)
from shanks_principal_generator import root_ideal
from shanks_small_class_ideals import ideal_basis, scale_product, scaled_inverse
from shanks_small_norm_search import norm


def brute_vertices(h, c, d):
    # The first period contains every Pareto minimum in the positive quadrant.
    hull = []
    for k in range(1, d//gcd(c, d)+1):
        v = (k*h, (k*c-1)%d+1)
        if hull and hull[-1][1] <= v[1]:
            continue
        while len(hull) >= 2:
            a, b = hull[-2:]
            if (b[0]-a[0])*(v[1]-b[1]) > (b[1]-a[1])*(v[0]-b[0]):
                break
            hull.pop()
        hull.append(v)
    return set(hull)


def check_hulls():
    cases = 0
    for d in range(1, 90):
        for c in range(d):
            for h in (1, 3, 7):
                vertices = positive_vertices([(h, c), (0, d)])
                assert vertices == brute_vertices(h, c, d), (h, c, d)
                assert all(x*y <= h*d for x, y in vertices)
                chain = sorted(vertices)
                for (x, y), (xx, yy) in zip(chain, chain[1:]):
                    step_k = (xx-x)//h
                    step_j = (yy-y-c*step_k)//d
                    length = gcd(step_k, step_j)
                    a, b = (xx-x)//length, (y-yy)//length
                    assert min(a,b) > 0 and x*b+y*a == h*d
                    assert length*a*b <= h*d
                    for j in range(1,length):
                        assert (x+j*a)*(y-j*b) <= (1+min(j,length-j))*h*d
                cases += 1
    # The uncompressed chain here has exponentially many points in the bit length.
    d = 2**1024+1
    assert positive_vertices([(1, d-1), (0, d)]) == {(1, d-1), (d-1, 1)}
    print(f"{cases} complete hulls and a 1025-bit long edge checked.")


def check_sectors():
    cases = 0
    for d in range(1, 20):
        for r in range(d):
            candidates = flag_candidates([(d, 0), (-r, 1)])
            best = min(map(split_product, candidates))
            # Each ideal contains dZ^2. The bound |X|,|Y| <= 3d for its
            # vertices follows from XY <= 3d. Inverting the coordinate maps
            # gives |a|,|b| <= 3d as well.
            possible = []
            for b in range(-3*d, 3*d+1):
                for a in range((-b*r)%d, 3*d+1, d):
                    if a == 0 and b < 0:
                        continue
                    value = split_product((a, b))
                    if value:
                        possible.append((value, (a, b)))
            assert min(v for v, _ in possible) == best
            assert {p for v, p in possible if v==best} == {p for p in candidates if split_product(p)==best}
            cases += 1
    print(f"All signed product minimizers in {cases} congruence lattices checked.")


def check_exterior():
    rng = Random(7110)
    cases = 0
    bases = []
    for t, m, r in ((7, 1, 0), (7, 17, 1), (7, 41, 2), (30, 1, 0), (26, 7, 4), (81, 165, 1)):
        if (r**3-t*r*r-(t+3)*r-1)%m:
            continue
        root = ideal_basis(root_ideal(m, r))
        bases.append((t, root))
        if m != 1:
            bases.append((t, scaled_inverse(t, root)))
    for t, basis in bases:
        m = abs(int(fmpz_mat(basis).det()))
        inverse = scaled_inverse(t, basis)
        if abs(int(fmpz_mat(inverse).det())) != m*m:
            continue
        theta = (0, 1, 0)
        s = sigma(theta, t)
        d0 = [x-y for x, y in zip(s, sigma(s, t))]
        derivative = (-(t+3), -2*t, 3)
        scalar, c1, c2 = multiply(derivative, d0, t)
        assert c1 == c2 == 0 and abs(scalar) == t*t+3*t+9
        for _ in range(45):
            coeff = [rng.randint(-20, 20) for _ in range(3)]
            if gcd(*coeff) != 1:
                continue
            beta = [sum(i*j for i, j in zip(coeff, col)) for col in zip(*basis)]
            ideal = scale_product(t, inverse, beta, m)
            sb = sigma(beta, t)
            ssb = sigma(sb, t)
            flags = []
            for gamma in basis:
                sg = sigma(gamma, t)
                left = multiply(sb, sigma(sg, t), t)
                right = multiply(ssb, sg, t)
                delta = [x-y for x, y in zip(left, right)]
                z = multiply(multiply(beta, delta, t), derivative, t)
                assert all(v%(m*scalar)==0 for v in z) and z[2]==0
                flags.append([v//(m*scalar) for v in z[:2]])
            assert row_hnf(flags) == row_hnf(linear_part(ideal))
            g, d, r0 = root_description(ideal)
            assert g*g*d == abs(int(fmpz_mat(ideal).det()))
            assert (r0**3-t*r0*r0-(t+3)*r0-1)%d == 0
            cases += 1
    print(f"{cases} fixed-vector exterior lattice identities checked by multiplication.")


def check_ideal_fibers():
    # Enumerate all primitive ideal HNFs with prescribed linear part, including
    # ideals at primes of the discriminant. Test the glue multiplicity bound.
    cases = count = overlaps = 0
    for t in (7, 12, 26):
        for g, d in product(range(1, 11), repeat=2):
            for r in range(d):
                if (r**3-t*r*r-(t+3)*r-1)%d:
                    continue
                for s in range(g):
                    choices = 0
                    for v in range(g*d):
                        basis = [(g*d, 0, 0), (-g*r, g, 0), (v, s, 1)]
                        products = [multiply(row, (0, 1, 0), t) for row in basis]
                        if row_hnf(basis+products) != row_hnf(basis):
                            continue
                        assert root_description(basis) == (g, d, r)
                        choices += 1
                    assert choices <= gcd(g, d, r-t-s)
                    overlaps += choices > 1
                    count += choices
                    cases += 1
    print(f"{count} primitive HNFs over {cases} fiber cases; {overlaps} cases had multiple lifts.")


def check_long_face():
    for n in (35, 77, 143, 899, 70747):
        t = (n**5-3)//2
        points = []
        for y in range((-n)%3, n, 3):
            b = (n+y)//3
            a = n-b
            assert readings(a, b) == (n, -y, n-y)
            assert 2*norm(t, a, b, 0) == -n*y*(n-y)+n**5*a*b*(a-b)
            points.append(y)
        assert gcd(n, points[0]) == gcd(n, points[-1]) == 1
        hits = sum(1<gcd(n, y)<n for y in points)
        assert hits and any(s*s >= 4*n and isqrt(s*s-4*n)**2 == s*s-4*n
                            for s in (3*hits-2, 3*hits, 3*hits+2))
    print("Public collinear face, endpoint gcds and interior factors checked.")


if __name__ == "__main__":
    check_hulls()
    check_sectors()
    check_exterior()
    check_ideal_fibers()
    check_long_face()
