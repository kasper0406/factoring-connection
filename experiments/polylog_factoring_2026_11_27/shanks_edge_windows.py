"""Search short intervals on the finite faces of a cubic determinant lattice."""
import argparse
from dataclasses import dataclass, field
from functools import lru_cache
from math import gcd, isqrt
from random import Random, SystemRandom

from flint import fmpz, fmpz_mat, fmpz_mod_poly_ctx, fmpz_poly
from sympy import primerange

from src.trackE.coppersmith import build_basis, rigorous_ok
from shanks_auxiliary_powers import auxiliary_powers
from shanks_class_minimum import class_minimum, cross
from shanks_determinant_flags import SECTORS, linear_part, positive_vertices, root_description, row_hnf
from shanks_principal_generator import root_ideal
from shanks_small_class_ideals import ideal_basis, scale_product, scaled_inverse
from shanks_small_norm_search import ceil_root, norm


@dataclass(frozen=True)
class Face:
    x: int
    y: int
    dx: int
    dy: int
    length: int
    sector: tuple = field(repr=False)

    def tangent_coefficients(self):
        (i, j), (k, l) = self.sector
        det = i*l-j*k
        a, off_a = divmod(l*self.dx-j*self.dy, det)
        b, off_b = divmod(i*self.dy-k*self.dx, det)
        assert off_a == off_b == 0
        return a, b

    def forms(self):
        return ((self.x, self.dx), (self.y, self.dy), (self.x+self.y, self.dx+self.dy))


def faces(lattice):
    for (i, j), (k, l) in SECTORS:
        image = [(i*a+j*b, k*a+l*b) for a, b in lattice]
        (h, c), (_, d) = row_hnf(image)
        vertices = sorted(positive_vertices(image))
        if len(vertices) == 1:
            yield Face(*vertices[0], 0, 0, 0, ((i, j), (k, l)))
        for (x, y), (xx, yy) in zip(vertices, vertices[1:]):
            step_h = (xx-x)//h
            step_d = (yy-y-c*step_h)//d
            length = gcd(step_h, step_d)
            dx, dy = (xx-x)//length, (yy-y)//length
            assert dx*y-dy*x == h*d
            yield Face(x, y, dx, dy, length, ((i, j), (k, l)))


def windows(length, radius):
    intervals = []
    for center in (0, length//2, length):
        left, right = max(0, center-radius), min(length, center+radius)
        if intervals and left <= intervals[-1][1]+1:
            intervals[-1] = (intervals[-1][0], right)
        else:
            intervals.append((left, right))
    return intervals


@lru_cache(maxsize=128)
def parameters(n, radius):
    lower = isqrt(n)//2
    for rank in range(3, n.bit_length()+4, 2):
        power = (rank-1)//2
        if rigorous_ok(n, lower, radius, rank, power):
            return lower, rank, power
    raise ValueError("window exceeds the certified block size")


def progression_hit(n, start, step, left, right, direct_limit=64):
    """Return (factor, index), with index None if the step itself gives the factor.

    Complete for a balanced semiprime in the indicated window using ordinary
    gcds after removing the common whole-n content of the two coefficients.
    """
    if n < 9 or left > right:
        raise ValueError("expected n >= 9 and a nonempty interval")
    if start == step == 0:
        return None
    while start % n == step % n == 0:
        start //= n
        step //= n
    common = gcd(step, n)
    if 1 < common < n:
        return common, None
    if common == n:
        factor = gcd(start, n)
        return (factor, left) if 1 < factor < n else None
    inv = pow(step, -1, n)
    block_radius = max(1, isqrt(isqrt(n))//16)
    for lo in range(left, right+1, 2*block_radius+1):
        hi = min(right, lo+2*block_radius)
        if hi-lo+1 <= direct_limit or hi == lo or n < 16**4:
            indices = range(lo, hi+1)
        else:
            mid = (lo+hi)//2
            radius = hi-mid
            lower, rank, power = parameters(n, radius)
            offset = (start*inv+mid) % n
            basis = build_basis(n, offset, radius, rank, power)
            row = fmpz_mat(basis).lll(delta=.99, eta=.51, gram="exact").tolist()[0]
            assert sum(abs(int(x)) for x in row) < lower**power
            poly = fmpz_poly([int(x)//radius**j for j, x in enumerate(row)])
            indices = [mid+int(root) for root, _ in poly.roots() if lo <= mid+root <= hi]
        for index in indices:
            factor = gcd(n, start+step*index)
            if 1 < factor < n:
                return factor, index
    return None


def window_trial(n, boundary, radius):
    for face in boundary:
        for lo, hi in windows(face.length, radius):
            for start, step in face.forms():
                hit = progression_hit(n, start, step, lo, hi)
                if hit:
                    return face, start, step, hit
    return None


def oracle_positions(n, p, face):
    """First raw point hits at each hidden prime, for evaluation after the search."""
    q = n//p
    for start, step in face.forms():
        if start == step == 0:
            continue
        while start % n == step % n == 0:
            start //= n
            step //= n
        for prime in (p, q):
            if step % prime:
                residue = (-start*pow(step, -1, prime)) % prime
                stride = prime
            elif start % prime == 0:
                residue, stride = 0, 1
            else:
                continue
            for j in (residue, residue+stride):
                if j <= face.length and 1 < gcd(n, start+step*j) < n:
                    yield j
                    break


def sample_split_prime(n, t, rng):
    """Rejection sample a prime and a public degree-one root near n^4."""
    bound = n**4
    tried = 0
    while True:
        m = rng.randrange(bound, 2*bound)
        tried += 1
        if not fmpz(m).is_prime() or (t*t+3*t+9) % m == 0:
            continue
        poly = fmpz_mod_poly_ctx(m)([-1, -(t+3), -t, 1])
        roots = sorted(int(r) for r, _ in poly.roots())
        if roots:
            assert len(roots) == 3
            return m, roots[0], tried


def certified_edge(n, boundary):
    for face in boundary:
        if face.length >= 2*isqrt(n)+2:
            for start, step in face.forms():
                if gcd(step, n) == 1:
                    return face, start, step
    return None


def generator_matches(t, ideal, modulus, root, tangent):
    a, b = tangent
    u = abs(int(fmpz_mat(ideal).det()))
    if abs(norm(t, a, b, 0)) != modulus*u:
        return False
    # Compute (a+b*theta) / U and compare all three basis rows.
    quotient = scale_product(t, scaled_inverse(t, ideal), (a, b, 0), u)
    return quotient == ideal_basis(root_ideal(modulus, root))


def linear_quotient(t, modulus, root, a, b):
    """Compute (a+b*theta) / (modulus, theta-root) as an integral ideal."""
    if (a+b*root) % modulus:
        raise ValueError("the linear element must vanish at the auxiliary root")
    index, remainder = divmod(abs(norm(t, a, b, 0)), modulus)
    if remainder or index == 0:
        raise ValueError("the auxiliary index must divide a nonzero norm")
    if gcd(a, b) == 1:
        quotient_root = -a*pow(b, -1, index) % index
        return ideal_basis(root_ideal(index, quotient_root))
    auxiliary = ideal_basis(root_ideal(modulus, root))
    return scale_product(t, scaled_inverse(t, auxiliary), (a, b, 0), modulus)


def binary_representative(t, modulus, root):
    """Minimize the norm on the candidate vertices of the three binary sectors."""
    lattice = [(modulus, 0), (-root, 1)]
    # Use x=b, y=a-b, z=x+y=a. The sign sectors here concern real norm factors.
    fan = (((0, 1), (1, -1)), ((-1, 1), (1, 0)), ((0, 1), (-1, 0)))
    candidates = {(modulus, 0)}
    for (i, j), (k, l) in fan:
        det = i*l-j*k
        image = [(i*a+j*b, k*a+l*b) for a, b in lattice]
        for x, y in positive_vertices(image):
            candidates.add(((l*x-j*y)//det, (i*y-k*x)//det))
    # The two other primitive axis generators have the same norm as modulus,
    # since root and root+1 are units modulo m and theta, theta+1 are units.
    a, b = min(candidates, key=lambda w: (abs(norm(t, *w, 0)), w))
    return a, b, linear_quotient(t, modulus, root, a, b)


def empty_box(lattice, limits):
    """Certify that a centered integer box has no nonzero lattice vector."""
    h, s, v = limits
    scale = (s*v, h*v, h*s)
    reduced = fmpz_mat([[x*c for x, c in zip(row, scale)] for row in lattice]).lll(
        delta=.99, eta=.51, gram="exact")
    rows = [tuple(map(int, row)) for row in reduced.tolist()]
    g1 = sum(x*x for x in rows[0])
    g2 = sum(x*x for x in cross(rows[0], rows[1]))
    g3 = int(reduced.det())**2
    radius2 = 3*(h*s*v)**2
    return g1 > radius2 and g2 > radius2*g1 and g3 > radius2*g2


def certify_binary_minimum(t, modulus, root, candidate_norm):
    """Exclude a smaller nonbinary element using exact Gram determinant bounds.

    The candidate norm is the minimum over the complete rational fan and its axes.
    The caller supplies an invertible root ideal and a Shanks parameter t >= 7.
    """
    b = 4*ceil_root((candidate_norm+t-1)//t, 3)
    h = ceil_root(candidate_norm, 3)+(2*b+t-1)//t
    if 128*(b+h+1) >= t:
        return False, 0
    limit = 8*candidate_norm//(t*t)
    calls = 0
    if limit == 0:
        return True, calls
    for _ in range(3):
        conjugate = (-1-pow(root, -1, modulus)) % modulus
        lattice = [(modulus, 0, 0), (-(1+root)%modulus, 1, 0), (-conjugate%modulus, 0, 1)]
        calls += 1
        if not empty_box(lattice, (limit, limit, limit)):
            for i in range(limit.bit_length()):
                low_h = 1 << i
                for j in range((limit//low_h).bit_length()):
                    low_s = 1 << j
                    limits = (2*low_h-1, 2*low_s-1, limit//(low_h*low_s))
                    calls += 1
                    if not empty_box(lattice, limits):
                        return False, calls
        root = conjugate
    return True, calls


def select_certified_prime_edge(n, rng=None):
    """Las Vegas selection on sufficiently large balanced semiprimes."""
    if n < 25 or gcd(n, 6) != 1:
        raise ValueError("expected n >= 25 coprime to 6")
    rng = SystemRandom() if rng is None else rng
    t = (n**5-3)//2
    while True:
        modulus, root, _ = sample_split_prime(n, t, rng)
        a, b, ideal = binary_representative(t, modulus, root)
        exact, _ = certify_binary_minimum(t, modulus, root, abs(norm(t, a, b, 0)))
        if not exact:
            _, ideal = class_minimum(t, scaled_inverse(t, root_ideal(modulus, root)))
        boundary = list(faces(linear_part(ideal)))
        certificate = certified_edge(n, boundary)
        if certificate is not None:
            return modulus, root, ideal, certificate


def experiment(n, p=None, controls=0, prime_seed=None, sample_prime=False, binary=False, certify_only=False):
    if n < 25 or gcd(n, 6) != 1 or controls < 0:
        raise ValueError("expected n >= 25 coprime to 6 and a nonnegative control count")
    t = (n**5-3)//2
    if prime_seed is None and not sample_prime:
        first = next(auxiliary_powers(n, t, primerange(5, 258)), None)
        if first is None:
            print(f"n={n} no auxiliary prime", flush=True)
            return
        _, _, modulus, root = first
        tried = 0
    else:
        rng = SystemRandom() if prime_seed is None else Random(prime_seed+n)
        modulus, root, tried = sample_split_prime(n, t, rng)
    if binary:
        a, b, ideal = binary_representative(t, modulus, root)
        exact, cells = certify_binary_minimum(t, modulus, root, abs(norm(t, a, b, 0)))
        print(f"binary_minimum_certified={exact} exclusion_boxes={cells}", flush=True)
    else:
        _, ideal = class_minimum(t, scaled_inverse(t, root_ideal(modulus, root)))
    native = list(faces(linear_part(ideal)))
    radius = isqrt(isqrt(n))
    if certify_only:
        lengths = [face.length for face in native if certified_edge(n, [face])]
        print(f"bits={n.bit_length()} modulus_bits={modulus.bit_length()} "
              f"index_bits={int(fmpz_mat(ideal).det()).bit_length()} "
              f"faces={len(native)} certified_edges={len(lengths)} "
              f"longest_certified_length_bits={max(lengths, default=0).bit_length()}", flush=True)
        return

    def summarize(boundary):
        hit = window_trial(n, boundary, radius)
        vertex = any(1 < gcd(n, a+b*j) < n for f in boundary for a, b in f.forms()
                     for j in (0, f.length))
        full = None if p is None else any(any(True for _ in oracle_positions(n, p, f)) for f in boundary)
        return vertex, hit, full

    vertex, hit, full = summarize(native)
    longest_face = max(native, key=lambda f: f.length)
    longest = longest_face.length
    linear_generator = generator_matches(t, ideal, modulus, root, longest_face.tangent_coefficients())
    certified = certified_edge(n, native) is not None
    print(f"auxiliary={modulus} trials={tried} linear_generator={linear_generator} certified={certified}", flush=True)
    print(f"n={n} H={radius} vertex={vertex} hit={hit} full={full} longest={longest}", flush=True)
    if controls:
        rng = Random(41031+n)
        g, d, _ = root_description(ideal)
        counts = [0, 0, 0]
        for _ in range(controls):
            r = rng.randrange(d)
            v, h, full_hit = summarize(list(faces([(g*d, 0), (-g*r, g)])))
            for j, found in enumerate((v, h, full_hit)):
                counts[j] += bool(found)
        print(f"controls={controls} vertex,window,full={counts}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", nargs="+", help="n or n:p with an evaluation-only factor")
    parser.add_argument("--certify-only", action="store_true", help="skip the window search and report edge certificates")
    parser.add_argument("--binary", action="store_true", help="use the two-dimensional generator search")
    parser.add_argument("--controls", type=int, default=0)
    parser.add_argument("--sample-prime", action="store_true", help="sample a fresh split prime")
    parser.add_argument("--prime-seed", type=int, help="sample a split prime in [n^4,2n^4)")
    args = parser.parse_args()
    if args.certify_only and args.controls:
        parser.error("--certify-only and --controls request different experiments")
    for item in args.inputs:
        fields = list(map(int, item.split(":")))
        if len(fields) > 2 or (len(fields) == 2 and
                               (not 1 < fields[1] < fields[0] or fields[0] % fields[1]
                                or fields[0] == fields[1]**2 or not fmpz(fields[1]).is_prime()
                                or not fmpz(fields[0]//fields[1]).is_prime())):
            parser.error("expected n or n:p with distinct prime factors p and n/p")
        experiment(*fields, controls=args.controls, prime_seed=args.prime_seed, sample_prime=args.sample_prime,
                   binary=args.binary, certify_only=args.certify_only)
