"""Exact rational preimages of small boxes for hidden-prime polynomial transfers."""
from dataclasses import dataclass
from fractions import Fraction
from math import comb, factorial, gcd, isqrt, lcm

from flint import fmpz_mat
from sympy import Poly, Rational, Symbol, integer_nthroot

from shanks_rational_windows import primitive_points, single_window


def eval_poly(coeff, x):
    value = 0
    for a in reversed(coeff):
        value = value*x+a
    return value


def eval_form(coeff, s, h):
    degree = len(coeff)-1
    return sum(c*s**i*h**(degree-i) for i, c in enumerate(coeff))


def resultant(f, g):
    """Homogeneous resultant up to sign, including a possible root at infinity."""
    d = len(f)-1
    if len(g) != d+1 or d == 0:
        raise ValueError("expected equal positive homogeneous degrees")
    rows = [[0]*j+list(poly)+[0]*(d-1-j) for poly in (f, g) for j in range(d)]
    return int(fmpz_mat(rows).det())


def translate(poly, r):
    d = len(poly)-1
    return tuple(sum(comb(j, i)*r**(j-i)*poly[j] for j in range(i, d+1)) for i in range(d+1))


def valid_transfer(n, r, target, f, g, order):
    """Check the universal two-prime divisibilities using only their product."""
    if len(f) != len(g) or not 1 <= order < len(f):
        return False
    u = translate([a-target*b for a, b in zip(f, g)], r)
    v = translate(g, r)
    return all(x % n**max(1, order-i) == 0 and y % n**max(0, order-i) == 0
               for i, (x, y) in enumerate(zip(u, v)))


def transfer_basis(n, r, target, degree, order):
    """Basis in ordinary monomial coefficients, stored as (F then G)."""
    if not 1 <= order <= degree:
        raise ValueError("expected 1 <= order <= degree")
    rows = []
    for i in range(degree+1):
        base = [comb(i, j)*(-r)**(i-j) for j in range(i+1)]+[0]*(degree-i)
        u = [n**max(1, order-i)*c for c in base]
        v = [n**max(0, order-i)*c for c in base]
        rows.extend([u+[0]*(degree+1), [target*c for c in v]+v])
    return rows


def select_transfer(n, r, target, degree, order):
    """Try reduced rows and then basis generators, requiring nonzero resultant."""
    basis = transfer_basis(n, r, target, degree, order)
    reduced = fmpz_mat(basis).lll(delta=.99, eta=.51, gram="exact").tolist()
    for row in reduced:
        f, g = tuple(map(int, row[:degree+1])), tuple(map(int, row[degree+1:]))
        if resultant(f, g):
            return f, g
    # These two generators have disjoint sets of zeros as binary forms.
    row = [a+b for a, b in zip(basis[0], basis[-1])]
    f, g = tuple(row[:degree+1]), tuple(row[degree+1:])
    assert resultant(f, g)
    return f, g


def dual_basis(n, r, center, width, height):
    """Construct a determinant-n switch with bounded output-window area."""
    center, width, height = map(Fraction, (center, width, height))
    original = fmpz_mat([[1, -r], [0, n]])
    scale = lcm(width.denominator, (center*height).denominator, height.denominator)
    transform = fmpz_mat([[int(width*scale), int(center*height*scale)], [0, int(height*scale)]])
    _, ops = (original*transform).lll(delta=.99, eta=.51, gram="exact", transform=True)
    rows = [tuple(map(int, row)) for row in (ops*original).tolist()]
    for a, _ in rows:
        common = gcd(n, a)
        if 1 < common < n:
            return common, None
    if gcd(n, rows[1][0]) != 1:
        rows.reverse()
    target = rows[0][0]*pow(rows[1][0], -1, n) % n
    lower = isqrt(n)//2
    bounds = [(abs(a)*width+abs(a*center+b)*height)/lower for a, b in rows]
    return None, (target, rows, bounds)


def dual_square(n, r, center, width, height):
    """Pack a supplied input window into the coordinate squares of a dual basis."""
    factor, data = dual_basis(n, r, center, width, height)
    if factor:
        return factor, None
    target, rows, bounds = data
    forms = [(b*b, 2*a*b, a*a) for a, b in rows]
    return None, (target*target % n, *forms, bounds[0]**2, bounds[1]**2)


def roots_enclosed(coeff, precision):
    """Rational enclosures for every real root, each of width at most precision."""
    coeff = list(map(Fraction, coeff))
    while coeff and not coeff[-1]:
        coeff.pop()
    if len(coeff) <= 1:
        return []
    scale = lcm(*(c.denominator for c in coeff))
    terms = [int(scale*c) for c in coeff]
    if len(terms) == 2:
        root = Fraction(-terms[0], terms[1])
        return [(root, root)]
    if len(terms) == 3:
        c, b, a = terms
        delta = b*b-4*a*c
        if delta < 0:
            return []
        unit = max(1, -((-Fraction(1, 2*abs(a)))//precision))
        floor = isqrt(delta*unit*unit)
        ceiling = floor + (floor**2 != delta*unit**2)
        intervals = []
        for sign in (-1, 1):
            ends = [Fraction(-b*unit+sign*v, 2*a*unit) for v in (floor, ceiling)]
            intervals.append((min(ends), max(ends)))
        return intervals
    poly = Poly.from_list(terms[::-1], gens=Symbol('x'))
    return [(Fraction(a), Fraction(b)) for (a, b), _ in poly.intervals(eps=Rational(precision))]


def range_poly(poly, lo, hi):
    low = high = Fraction(0)
    for coeff in reversed(poly):
        values = (lo*low, hi*low, lo*high, hi*high)
        low, high = min(values)+coeff, max(values)+coeff
    return low, high


def sublevel_cover(forms, bounds, precision):
    """Cover the simultaneous real sublevel set, preserving isolated feasible points."""
    ends = []
    for poly, bound in zip(forms, bounds):
        if not any(poly[1:]):
            if abs(poly[0]) > bound:
                return []
            continue
        for sign in (-1, 1):
            ends.extend(roots_enclosed([poly[0]+sign*bound, *poly[1:]], precision))
    clusters = []
    for lo, hi in sorted(ends):
        if clusters and lo <= clusters[-1][1]:
            clusters[-1] = (clusters[-1][0], max(hi, clusters[-1][1]))
        else:
            clusters.append((lo, hi))
    pieces = []
    for i, (lo, hi) in enumerate(clusters):
        spans = [range_poly(poly, lo, hi) for poly in forms]
        if all(a <= bound and b >= -bound for (a, b), bound in zip(spans, bounds)):
            pieces.append((lo, hi))
        if i+1 < len(clusters):
            stop = clusters[i+1][0]
            mid = (hi+stop)/2
            if all(abs(eval_poly(poly, mid)) <= bound for poly, bound in zip(forms, bounds)):
                pieces.append((hi, stop))
    return pieces


def witnesses_in_interval(n, r, lo, hi, height):
    """Cover a slope interval directly at the already selected height band."""
    mid = (lo+hi)/2
    width = max((hi-lo)*height/2, Fraction(1, 2*height))
    if width*height <= 256:
        for slope in primitive_points(1, 0, mid, width, height):
            divisor = gcd(n, slope.numerator-r*slope.denominator)
            if 1 < divisor < n:
                yield slope, divisor
        return
    block = max(1, isqrt(isqrt(n))//16)
    pieces = max(1, -((-width*height)//block))
    for i in range(pieces):
        center = lo+(2*i+1)*(hi-lo)/(2*pieces)
        subwidth = width/pieces
        yield from single_window(n, r, center, subwidth, height).items()


@dataclass
class Search:
    hits: dict
    bands: int = 0
    windows: int = 0
    max_area: Fraction = Fraction(0)


def bounded_preimages(n, r, f, g, center, width, height, scale=1, denominator_cap=None):
    """Find every proper witness with raw image in the given scaled output box.

    A supplied denominator cap intersects the search with 1 <= h <= cap.
    Runtime is polynomial under the resultant condition in the accompanying note.
    """
    center, width, height = map(Fraction, (center, width, height))
    if min(width, height, scale) <= 0:
        raise ValueError("expected positive bounds")
    res = abs(resultant(f, g))
    if not res:
        raise ValueError("common projective root; reduce the pair first")
    d = len(f)-1
    forms = (tuple(x-center*y for x, y in zip(f, g)), tuple(g))
    bounds = (width*scale, height*scale)
    coeff = max(map(abs, (*f, *g)))
    max_value = max(bounds[0]+abs(center)*bounds[1], bounds[1])
    height_power = 2*d*factorial(2*d-1)*coeff**(2*d-1)*max_value/res
    cap = int(integer_nthroot(int(height_power//1), d)[0])
    if denominator_cap is not None:
        cap = min(cap, denominator_cap)
    answer = Search({})
    start = 1
    while start <= cap:
        stop = min(2*start-1, cap)
        local_bounds = tuple(b/start**d for b in bounds)
        pieces = sublevel_cover(forms, local_bounds, Fraction(1, stop**2))
        answer.bands += 1
        if not pieces:
            break  # the continuous conditions only tighten with increasing height
        for lo, hi in pieces:
            half_width = max((hi-lo)*stop/2, Fraction(1, 2*stop))
            answer.windows += 1
            answer.max_area = max(answer.max_area, half_width*stop)
            for slope, divisor in witnesses_in_interval(n, r, lo, hi, stop):
                s, h = slope.as_integer_ratio()
                if start <= h <= stop and all(abs(eval_form(poly, s, h)) <= b
                                              for poly, b in zip(forms, bounds)):
                    answer.hits[slope] = divisor
        start = stop+1
    return answer


def transfer_preimages(n, r, target, f, g, order, center, width, height, denominator_cap=None,
                       primitive=False):
    """Recover input witnesses satisfying the bounds after division by their prime power."""
    if not valid_transfer(n, r, target, f, g, order):
        raise ValueError("forms do not satisfy the transfer conditions")
    upper = 2*(isqrt(n)+1)
    index = 1
    if primitive:
        degree = len(f)-1
        index = abs(resultant(f, g)) // n**(degree+order*(order-1))
        if not index:
            raise ValueError("positive residual resultant required")
    answer = bounded_preimages(n, r, f, g, center, width, height, upper**order*index, denominator_cap)
    hits = {}
    for slope, prime in answer.hits.items():
        s, h = slope.as_integer_ratio()
        x, y = eval_form(f, s, h), eval_form(g, s, h)
        power = prime**order
        if primitive:
            power = gcd(x, y)
            if ((x-target*y)//power) % (n//prime):
                continue
        if abs(x-center*y) <= power*width and abs(y) <= power*height:
            hits[slope] = prime
    answer.hits = hits
    return answer


def projective_base_line(f, g, prime):
    """Return a linear equation cutting out the unique base point at a simple prime."""
    from flint import fmpz_mod_poly_ctx
    if f[-1] % prime == g[-1] % prime == 0:
        return 0, 1
    ctx = fmpz_mod_poly_ctx(prime)
    common = ctx(list(f)).gcd(ctx(list(g)))
    if common.degree() != 1:
        raise ValueError("expected a single simple projective base point")
    return int(common[1]), int(common[0])


def substitute_basis(form, cols):
    """Substitute two integral columns as a basis in a binary form."""
    from flint import fmpz_poly
    (a, c), (b, d) = cols
    x, y = fmpz_poly([b,a]), fmpz_poly([d,c])
    result = sum(k*x**i*y**(len(form)-1-i) for i, k in enumerate(form))
    return tuple(int(result[i]) for i in range(len(form)))


def residual_lattices(f, g, primes):
    """For every subset yield its index and a basis for the matching congruence lattice."""
    branches = [(1, ((1,0), (0,1)))]
    for prime in primes:
        u, v = projective_base_line(f, g, prime)
        added = []
        for m, ((a,c),(b,d)) in branches:
            x, y = (u*a+v*c) % prime, (u*b+v*d) % prime
            if x:
                k = -y*pow(x,-1,prime) % prime
                cols = ((prime*a,prime*c), (a*k+b,c*k+d))
            else:
                assert y
                cols = ((a,c), (prime*b,prime*d))
            added.append((m*prime, cols))
        branches.extend(added)
    return branches


def squarefree_preimages(n, r, target, f, g, order, center, width, height, primes):
    """Find primitive-image witnesses using a supplied squarefree residual factorization.

    Return (direct factor or None, witness dictionary). Cost includes one
    polynomial-time preimage search per divisor at the nominal output threshold.
    """
    from flint import fmpz
    from math import prod
    degree = len(f)-1
    if not valid_transfer(n,r,target,f,g,order):
        raise ValueError("invalid transfer")
    mu, off = divmod(abs(resultant(f,g)), n**(degree+order*(order-1)))
    primes = tuple(primes)
    if (off or prod(primes) != mu or gcd(mu,n) != 1 or len(set(primes)) != len(primes)
            or not all(p >= 2 and fmpz(p).is_prime() for p in primes)):
        raise ValueError("expected a supplied squarefree residual prime factorization coprime to n")
    hits = {}
    for m, cols in residual_lattices(f, g, primes):
        (a,c),(b,d) = cols
        leading = gcd(n, a-r*c)
        if 1 < leading < n:
            return leading, hits
        if leading == n:
            cols = tuple(reversed(cols))
            (a,c),(b,d) = cols
        new_r = (r*d-b)*pow(a-r*c, -1, n) % n
        forms = []
        for form in (f,g):
            coeffs = substitute_basis(form, cols)
            assert all(k % m == 0 for k in coeffs)
            forms.append(tuple(k//m for k in coeffs))
        assert abs(resultant(*forms)) == abs(resultant(f,g))*m**(degree*(degree-2))
        ans = transfer_preimages(n,new_r,target,*forms,order,center,width,height)
        for z, ell in ans.hits.items():
            x, y = z.as_integer_ratio()
            s, h = a*x+b*y, c*x+d*y
            if not h:
                continue
            orig = Fraction(s,h)
            s, h = orig.as_integer_ratio()
            A, B = eval_form(f,s,h), eval_form(g,s,h)
            content = gcd(A,B)
            if (((A-target*B)//content) % (n//ell) == 0 and
                    abs(A-center*B) <= content*width and abs(B) <= content*height):
                hits[orig] = ell
    return None, hits
