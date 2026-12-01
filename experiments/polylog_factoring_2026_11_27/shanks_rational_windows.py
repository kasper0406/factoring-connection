"""Exact single-prime and paired-prime searches in skew rational windows."""
from fractions import Fraction
from math import comb, gcd, isqrt, lcm, prod

from flint import fmpz_mat, fmpz_poly

from shanks_edge_windows import parameters
from src.trackE.coppersmith import build_basis


def modular_fraction(value, n):
    value = Fraction(value)
    return value.numerator * pow(value.denominator, -1, n) % n


def cubic_targets(modulus, a, b):
    """Yield the public root, its evaluation on w, and the complementary product/m."""
    roots = (Fraction(1), Fraction(-2), Fraction(-1, 2))
    values = [a + b*x for x in roots]
    for i, root in enumerate(roots):
        yield root, values[i], prod(values[:i] + values[i+1:]) / modulus


def single_window(n, target, center, width, height):
    """List all primitive ratios in the certified window giving a proper factor."""
    center, width = Fraction(center), Fraction(width)
    if width <= 0 or height < 1:
        raise ValueError("expected positive width and height")
    if n < 16**4 or width*height <= 16:
        hits = {}
        for z in primitive_points(1, 0, center, width, height):
            divisor = gcd(n, z.numerator-target*z.denominator)
            if 1 < divisor < n:
                hits[z] = divisor
        return hits
    lower, rank, power = parameters(n, width*height)
    integral_part = center // 1
    alpha = center - integral_part
    residue = (target - integral_part) % n
    degree = rank-1
    # E*(width*X + alpha*height*Y, height*Y) is integral in both coordinates.
    scale = lcm(width.denominator, (alpha*height).denominator)
    u, c, v = int(scale*width), int(scale*alpha*height), scale*height
    transform = [[comb(j, i) * u**i * c**(j-i) * v**(degree-j)
                  if i <= j else 0 for i in range(rank)] for j in range(rank)]
    basis = fmpz_mat(build_basis(n, -residue, 1, rank, power)) * fmpz_mat(transform)
    row = [int(x) for x in basis.lll(delta=.99, eta=.51, gram="exact").tolist()[0]]
    if sum(map(abs, row)) >= scale**degree * lower**power:
        raise ArithmeticError("short polynomial failed its exact norm certificate")
    hits = {}
    for factor, _ in fmpz_poly(row).factor()[1]:
        if factor.degree() != 1:
            continue
        z = Fraction(-int(factor[0]), int(factor[1]))
        slope = center + width*z/height
        s, h = slope.as_integer_ratio()
        g = gcd(n, s - target*h)
        if h <= height and abs(s-center*h) <= width and 1 < g < n:
            hits[slope] = g
    return hits


def covering_window(n, target, center, width, height):
    """Cover a requested window by smaller certified strips in dyadic height bands."""
    center, width = Fraction(center), Fraction(width)
    if width <= 0 or height < 1:
        raise ValueError("expected positive width and height")
    block = max(1, isqrt(isqrt(n))//16)
    if width*height <= block:
        return single_window(n, target, center, width, height)
    found = {}
    lo = 1
    while lo <= height:
        hi = min(2*lo-1, height)
        reduced = min(width, Fraction(block, hi))
        if reduced == width:
            centers = (center,)
        else:
            span = width/lo
            pieces = max(1, -((-span*hi)//reduced))
            centers = (center-span + (2*i+1)*span/pieces for i in range(pieces))
        for shifted in centers:
            for z, g in single_window(n, target, shifted, reduced, hi).items():
                if lo <= z.denominator <= hi and abs((z-center)*z.denominator) <= width:
                    found[z] = g
        lo = hi+1
    return found


def gram_schmidt(rows):
    stars, lengths, mu = [], [], []
    for row in rows:
        star = list(map(Fraction, row))
        coeff = []
        for previous, length in zip(stars, lengths):
            k = sum(x*y for x, y in zip(row, previous)) / length
            coeff.append(k)
            star = [x-k*y for x, y in zip(star, previous)]
        stars.append(star)
        lengths.append(sum(x*x for x in star))
        mu.append(coeff)
    return mu, lengths


def short_vectors(rows, mu, lengths, squared_radius):
    """Exact centered Fincke-Pohst enumeration, with at most three coordinates."""
    rank = len(rows)
    coeffs = [0]*rank

    def descend(i, budget):
        if i < 0:
            yield tuple(sum(coeffs[j]*rows[j][k] for j in range(rank)) for k in range(rank))
            return
        center = -sum(coeffs[j]*mu[j][i] for j in range(i+1, rank))
        radius = isqrt(int(budget // lengths[i]))
        base = int(center // 1)
        for v in range(base-radius-1, base+radius+2):
            remainder = budget - (v-center)**2*lengths[i]
            if remainder >= 0:
                coeffs[i] = v
                yield from descend(i-1, remainder)

    yield from descend(rank-1, squared_radius)


def primitive_points(modulus, target, center, width, height):
    """Enumerate primitive points in a sheared 2D congruence lattice and box."""
    center, width = Fraction(center), Fraction(width)
    vertical = width/height
    scale = lcm(center.denominator, vertical.denominator)
    rows = fmpz_mat([[modulus*scale, 0], [int((target-center)*scale), int(vertical*scale)]])
    rows = [list(map(int, row)) for row in rows.lll(delta=.99, eta=.51, gram="exact").tolist()]
    mu, lengths = gram_schmidt(rows)
    budget = 2*(width*scale)**2
    second_bound = isqrt(int(budget//lengths[1]))
    for y in range(-second_bound, second_bound+1):
        if y == 0:
            candidates = (-1, 1)
        else:
            mid = int((-y*mu[1][0])//1)
            radius = isqrt(int((budget-y*y*lengths[1])//lengths[0]))
            candidates = range(mid-radius-1, mid+radius+2)
        for x in candidates:
            u, v = (x*rows[0][j]+y*rows[1][j] for j in range(2))
            h = v//int(vertical*scale)
            s = Fraction(u, scale)+center*h
            if s.denominator != 1:
                raise ArithmeticError("failed to invert lattice scaling")
            if 1 <= h <= height and abs(u) <= width*scale and gcd(s.numerator, h) == 1:
                yield Fraction(s.numerator, h)


def paired_window(n, target, center, height, cutoff=None):
    """Return (status, factor, rational roots) for two local hits in the same window."""
    if height < 1:
        raise ValueError("expected positive height")
    cutoff = n.bit_length() if cutoff is None else cutoff
    if cutoff < 1:
        raise ValueError("expected a positive enumeration cutoff")
    center = Fraction(center)
    integer_part = center // 1
    alpha = center-integer_part
    r = (target-integer_part) % n
    c, d = alpha.as_integer_ratio()
    unit = d*d
    original = fmpz_mat([[1, 0, (-r*r) % n], [0, 1, -r], [0, 0, n]])
    # Coefficients of d^2 G(X+alpha), in descending order.
    transform = fmpz_mat([[unit, 2*c*d, c*c], [0, unit, c*d], [0, 0, unit]])
    reduced = (original * transform).lll(delta=.99, eta=.51, gram="exact")
    rows = [list(map(int, row)) for row in reduced.tolist()]
    mu, lengths = gram_schmidt(rows)
    bound = height**2*unit
    if min(lengths)*cutoff**2 < bound**2:
        return "crowded", None, ()
    for scaled_a, scaled_b, scaled_c in short_vectors(rows, mu, lengths, 6*bound**2):
        if not (0 < scaled_a <= bound and abs(scaled_b) <= 2*bound and abs(scaled_c) <= bound):
            continue
        a = scaled_a // unit
        b = (scaled_b-2*a*c*d) // unit
        v = (scaled_c-b*c*d-a*c*c) // unit
        if gcd(a, gcd(b, v)) != 1:
            continue
        discriminant = b*b-4*a*v
        if discriminant <= 0 or isqrt(discriminant)**2 != discriminant:
            continue
        root = isqrt(discriminant)
        slopes = tuple(integer_part+Fraction(-b+sign*root, 2*a) for sign in (-1, 1))
        if all(z.denominator <= height and abs((z-center)*z.denominator) <= height for z in slopes):
            gs = tuple(gcd(n, z.numerator-target*z.denominator) for z in slopes)
            if 1 < gs[0] < n and 1 < gs[1] < n and gs[0]*gs[1] == n:
                return "split", gs[0], slopes
    return "empty", None, ()


def shortest_transfer(n, target, center):
    """Find an exact shortest integral transfer in sheared (f,d,e) coordinates."""
    c, v = Fraction(center).as_integer_ratio()
    scale = v*v
    original = fmpz_mat([[1, target % n, (-target*target) % n], [0, n, 0], [0, 0, n]])
    transform = fmpz_mat([[scale, -c*v, -c*c], [0, scale, 2*c*v], [0, 0, scale]])
    reduced = (original*transform).lll(delta=.99, eta=.51, gram="exact")
    rows = [list(map(int, row)) for row in reduced.tolist()]
    mu, lengths = gram_schmidt(rows)
    bound = sum(x*x for x in rows[0])
    candidates = (z for z in short_vectors(rows, mu, lengths, bound) if any(z))
    x, y, z = min(candidates, key=lambda w: sum(a*a for a in w))
    f = x//scale
    d = (y+c*v*f)//scale
    e = (z-2*c*v*d+c*c*f)//scale
    assert (d-target*f) % n == (e+target*target*f) % n == 0
    return (d, e, f), Fraction(x*x+y*y+z*z, scale*scale)


def global_gap(n, target, center, height):
    """Sufficient exact certificate of no full-modulus vector in the square."""
    center = Fraction(center)
    c, d = center.as_integer_ratio()
    rows = fmpz_mat([[n*d, 0], [target*d-c, d]]).lll(delta=.99, eta=.51, gram="exact")
    _, lengths = gram_schmidt([list(map(int, row)) for row in rows.tolist()])
    return min(lengths) > 2*(height*d)**2
