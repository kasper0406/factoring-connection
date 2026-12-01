"""Exact public decoders for translated trace maps x + sign/x + k/m."""
from fractions import Fraction
from itertools import product
from math import comb, gcd, isqrt, lcm, prod

from flint import fmpz, fmpz_mat, fmpz_poly

from shanks_edge_windows import progression_hit
from shanks_rational_windows import covering_window, primitive_points
from shanks_transfer_preimages import eval_form, substitute_basis, witnesses_in_interval


def quadratic_window(n, form, center, width, height):
    """Find affine projective roots at a proper balanced factor in one certified strip.

    form is in ascending numerator degree and has unit leading coefficient.
    """
    center, width = Fraction(center), Fraction(width)
    if width*height <= 256:
        return {z for z in primitive_points(1, 0, center, width, height)
                if 1 < gcd(n, eval_form(form, *z.as_integer_ratio())) < n}
    lower = isqrt(n)//2
    area = width*height
    for power in range(1, n.bit_length()+1):
        rank = 4*power
        det = n**(power*(power+1))*area**(rank*(rank-1)//2)
        if rank**(2*rank)*2**(rank*(rank-1))*det**4 < lower**(4*power*rank):
            break
    else:
        raise ValueError("window exceeds the quadratic certificate")
    shift = center//1
    alpha = center-shift
    c, b, a = form
    inv = pow(a, -1, n)
    polynomial = fmpz_poly([((a*shift**2+b*shift+c)*inv) % n, (2*shift+b)*inv % n, 1])
    powers = [fmpz_poly([1])]
    for _ in range(power):
        powers.append(powers[-1]*polynomial)
    basis = []
    for row in range(rank):
        i = min(row//2, power)
        offset = row-2*i
        coeff = powers[i]*n**(power-i)
        basis.append([int(coeff[j-offset]) if offset <= j <= row else 0 for j in range(rank)])
    degree = rank-1
    scale = lcm(width.denominator, (alpha*height).denominator)
    u, c, v = int(scale*width), int(scale*alpha*height), scale*height
    change = [[comb(j,i)*u**i*c**(j-i)*v**(degree-j) if i <= j else 0
               for i in range(rank)] for j in range(rank)]
    lattice = fmpz_mat(basis)*fmpz_mat(change)
    row = list(map(int, lattice.lll(delta=.99, eta=.51, gram="exact").tolist()[0]))
    if sum(map(abs, row)) >= scale**degree*lower**power:
        raise ArithmeticError("quadratic norm certificate failed")
    answers = set()
    for linear, _ in fmpz_poly(row).factor()[1]:
        if linear.degree() == 1:
            root = Fraction(-int(linear[0]), int(linear[1]))
            z = center+width*root/height
            s, h = z.as_integer_ratio()
            if h <= height and abs(s-center*h) <= width and 1 < gcd(n, eval_form(form,s,h)) < n:
                answers.add(z)
    return answers


def rectangle_roots(n, form, width, height):
    """Return a coefficient gcd or primitive projective roots in a centered box."""
    for coefficient in form:
        divisor = gcd(n, coefficient)
        if 1 < divisor < n:
            return divisor, []
    if width == 0 or height == 0:
        axis = (0,1) if width == 0 else (1,0)
        return None, [axis] if max(width,height) and 1 < gcd(n, eval_form(form,*axis)) < n else []
    swap = form[2] % n == 0
    if swap:
        form = form[::-1]
        width, height = height, width
    if form[2] % n == 0:
        # Only a multiple of XY remains. Both axes have a whole-n gcd.
        if form[1] % n == 0 or max(width,height) < isqrt(n)//2:
            return None, []
        # Outside the small-box regime a coordinate may itself contain a factor.
        for value in range(1, max(width,height)+1):
            divisor = gcd(n, value)
            if 1 < divisor < n:
                return divisor, []
        return None, []
    block = max(256, isqrt(isqrt(isqrt(n)))//16)
    answers = set()
    lo = 1
    while lo <= height:
        hi = min(2*lo-1,height)
        radius = Fraction(width, lo)
        pieces = max(1, -((-radius*hi*hi)//block))
        half = radius*hi/pieces
        for i in range(pieces):
            center = -radius+(2*i+1)*radius/pieces
            for z in quadratic_window(n, form, center, half, hi):
                s,h = z.as_integer_ratio()
                if lo <= h and abs(s) <= width:
                    answers.add((h,s) if swap else (s,h))
        lo = hi+1
    return None, answers


def reduced_box(modulus, residue, width, height):
    """Columns for d = residue*c mod modulus and bounds on the new coordinates."""
    rows = fmpz_mat([[height, residue*width], [0, modulus*width]]).lll(
        delta=.99, eta=.51, gram="exact").tolist()
    cols = [(int(x)//height, int(y)//width) for x,y in rows]
    bounds = [(height*abs(c)+width*abs(d))//modulus for c,d in reversed(cols)]
    return cols, bounds


def trace_branches(side, k, m, sign, target, prime_powers):
    """Allocate denominator prime powers to a reduced input and its cancellation."""
    choices = []
    for prime, exponent in prime_powers:
        powers = [prime**j for j in range(exponent+1)]
        options = [(1,1,1)]
        for a in powers[1:]:
            for g in (powers if a==powers[-1] else (1,)):
                options.extend(((a,1,g),(1,a,g)))
        choices.append(options)
    for allocation in product(*choices):
        alpha, beta, g = (prod(t[j] for t in allocation) for j in range(3))
        if alpha < beta:  # x and sign/x give the same trace
            continue
        gamma = m//(alpha*beta)
        form = (sign*gamma*beta**2,k-m*target,gamma*alpha**2)
        # At the canceling primes the numerator supplies one linear congruence.
        ga, gb = gcd(g,alpha), gcd(g,beta)
        r1 = -sign*k*pow(gamma*beta**2,-1,ga) % ga
        r2 = -gamma*alpha**2*pow(k,-1,gb) % gb
        residue = r1+ga*((r2-r1)*pow(ga,-1,gb) % gb)
        yield side*g//m, g, residue, form, alpha, beta


def linear_box_factor(n, a, b, width, height):
    for coeff in (a,b):
        direct = gcd(n,coeff)
        if 1 < direct < n:
            return direct
    if not width or not height:
        return None
    if a%n == 0:
        a,b = b,a
        width,height = height,width
    if a%n:
        hits = covering_window(n,-b*pow(a,-1,n)%n,0,width,height)
        return next(iter(hits.values()),None)
    return None


def translated_trace_factor(n, target, side, shift, sign=1, prime_powers=None, modular_preimage=None):
    """Split if a proper witness of height <= side lifts under the specified shift.

    Supply the prime powers of a composite reduced denominator. The cost is
    polynomial in the input bits, the divisor count and 1 + side/(m*n**(1/8)).
    An immediate gcd or a nearby root can also give a split.
    """
    k,m = Fraction(shift).as_integer_ratio()
    if side < 1 or sign not in (-1,1):
        raise ValueError("expected positive side and sign +/-1")
    if prime_powers is None:
        prime_powers = [] if m == 1 else [(m,1)]
    prime_powers = tuple(prime_powers)
    if (any(e < 1 or e > m.bit_length() or p < 2 or not fmpz(p).is_prime()
            for p,e in prime_powers)
            or len({p for p,e in prime_powers}) != len(prime_powers)
            or prod(p**e for p,e in prime_powers) != m):
        raise ValueError("supply the prime factorization of the reduced denominator")
    for prime,_ in prime_powers:
        direct = gcd(n,prime)
        if direct != 1:
            return direct
    lines = []
    if modular_preimage is not None:
        direct = gcd(n,modular_preimage)
        if 1 < direct < n:
            return direct
        if direct == n:
            raise ValueError("modular preimage must be a unit")
        reciprocal = sign*pow(modular_preimage,-1,n)%n
        if (m*(modular_preimage+reciprocal-target)+k)%n:
            raise ValueError("incorrect modular preimage for this shift")
        lines = (modular_preimage,reciprocal)
    for product_bound, modulus, residue, form, alpha, beta in trace_branches(
            side,k,m,sign,target,prime_powers):
        lo = 1
        while lo <= product_bound:
            hi = min(2*lo-1, product_bound)
            width = product_bound//lo
            if modulus == 1:
                cols, bounds = ((1,0),(0,1)), (width,hi)
            else:
                cols, bounds = reduced_box(modulus,residue,width,hi)
            if lines:
                for root in lines:
                    a,b = (alpha*c-root*beta*d for c,d in cols)
                    direct = linear_box_factor(n,a,b,*bounds)
                    if direct:
                        return direct
                lo = hi+1
                continue
            pulled = substitute_basis(form, cols)
            direct, roots = rectangle_roots(n, pulled, *bounds)
            if direct:
                return direct
            for i,j in roots:
                c = cols[0][0]*i+cols[1][0]*j
                d = cols[0][1]*i+cols[1][1]*j
                divisor = gcd(n, eval_form(form,c,d))
                if 1 < divisor < n:
                    return divisor
            lo = hi+1
    return None


def oriented_denominator_factor(n, numerator_part, denominator_part, tau, side):
    """Use C/D and the public local input tau, with no shift or output numerator."""
    result = progression_hit(n,numerator_part,-tau*denominator_part,1,side)
    return result[0] if result else None


def compatible_denominator_factor(n, side, tau, sign, prime_powers):
    """Try all compatible numerators of a factored denominator at the natural height.

    A returned gcd is verified. Completeness holds if some translation of this
    denominator with public preimage tau has a proper rational output witness.
    """
    choices = []
    if sign not in (-1,1) or side<1:
        raise ValueError("expected positive side and sign +/-1")
    prime_powers = tuple(prime_powers)
    if len({p for p,_ in prime_powers}) != len(prime_powers):
        raise ValueError("expected distinct primes")
    for prime,exponent in prime_powers:
        if prime<2 or exponent<1 or not fmpz(prime).is_prime():
            raise ValueError("expected positive prime powers")
        direct = gcd(n,prime)
        if 1 < direct < n:
            return direct
        options = [(1,1,prime**exponent)]
        for j in range(1,exponent+1):
            penalty = prime**exponent if j<exponent else 1
            options.extend(((prime**j,1,penalty),(1,prime**j,penalty)))
        choices.append(options)
    direct = gcd(tau,n)
    if 1 < direct < n:
        return direct
    if direct==n:
        raise ValueError("modular preimage must be a unit")
    for allocation in product(*choices):
        alpha,beta,penalty = (prod(t[i] for t in allocation) for i in range(3))
        bound = side//penalty
        if alpha<beta or not bound:
            continue
        for root in {tau,sign*pow(tau,-1,n)%n}:
            residue = root*beta*pow(alpha,-1,n)%n
            lo = 1
            while lo<=bound:
                hi = min(2*lo-1,bound)
                slope_bound = Fraction(bound,lo**2)
                hit = next(witnesses_in_interval(n,residue,-slope_bound,slope_bound,hi),None)
                if hit:
                    return hit[1]
                lo=hi+1
    return None


def oriented_witness(shift, numerator_part, denominator_part, sign, side):
    """Decode the special lift x=C/(D*v) when C,D are the marked parts of den(shift)."""
    k,m = Fraction(shift).as_integer_ratio()
    c,d = numerator_part, denominator_part
    if min(c,d,side) < 1 or c*d != m or m <= side or gcd(c,d) != 1 or sign not in (-1,1):
        raise ValueError("expected coprime positive parts and denominator above the height")
    first = -sign*k*pow(d*d,-1,c) % c
    second = -c*c*pow(k,-1,d) % d
    v = (first + c*((second-first)*pow(c,-1,d) % d)) % m
    if not 1 <= v <= side:
        return None
    x = Fraction(c,d*v)
    z = x+sign/x+shift
    return z if z.denominator == v and abs(z.numerator) <= side else None
