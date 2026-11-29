"""Determine a short list for a mixed root modulo each small padding prime."""
from fractions import Fraction
from math import gcd
from flint import arb, ctx

from rational_square_buckets import _is_auxiliary_prime, integer_roots_from_lists


def requested_error(ell):
    return Fraction(1,(1 << 30)*ell**8)


def _ball(value):
    v = Fraction(value)
    return arb(v.numerator)/v.denominator


def mixed_residues(n, ell, reading):
    """Use a rational absolute approximation to 1/F(n*ell). Invalid blocks may be empty."""
    v = pow(n,-1,ell)
    with ctx.workprec(128+4*(n*ell).bit_length()):
        def secant(residue):
            M = n*ell
            gap = abs(M-2*(residue % M))
            return 1/(arb(gap)/(2*M)).sin_pi()**2

        public = 2*(secant(1)+secant(1-2*n*v))
        y = _ball(reading)
        denominator = 1-public*y
        if not denominator > 0:
            return ()
        g = 8*y/denominator
        C = (arb(2*v)/ell).cos_pi()
        middle = C*(g/2-1)
        discr = middle**2-C**2+g
        tol = arb(1)/((1 << 16)*ell**4)
        if discr+tol < 0:
            return ()
        def sqrt_clipped(z):
            return z.max(arb(0)).sqrt()
        near = sqrt_clipped(discr-tol)
        far = sqrt_clipped(discr+tol)
        bands = [(middle-far,middle-near),(middle+near,middle+far)]
        residues = []
        for r in range(ell):
            # The phase interval [r/ell,(r+1/2)/ell] stays on a monotone cosine arc.
            left, right = ((arb(2*r+j)/ell).cos_pi() for j in (0,1))
            if any(not ((left < lo and right < lo) or (left > hi and right > hi))
                   for lo, hi in bands):
                residues.append((-r*n) % ell)
                if len(residues) > 4:
                    return ()
        return tuple(residues)


def _split_short(n, read, error_budget, residue_list):
    if n < 9 or n % 2 == 0:
        raise ValueError("expected a product of two distinct odd prime powers")
    b = n.bit_length()
    ell = 2
    product = 1
    blocks = []
    while product.bit_length() <= 32*(b+1):
        ell = 3 if ell == 2 else ell+2
        while not _is_auxiliary_prime(ell):
            ell += 2
        if n % ell == 0:
            return ell
        reading = read(n*ell,error_budget(ell))
        blocks.append((ell,residue_list(n,ell,reading)))
        product *= ell
    for root in integer_roots_from_lists(n,blocks,bound=n,degree=8,list_limit=4,
                                        minimum_bits=32*(b+1)):
        if 1 < root < n-1 and root*root % n == 1:
            d = gcd(root-1,n)
            if 1 < d < n:
                return d
    raise ArithmeticError("no split from the supplied readings")

def split_short(n, read):
    """Split two distinct odd prime powers from reciprocal secant mass readings."""
    return _split_short(n,read,requested_error,mixed_residues)


def salie_error(ell):
    return Fraction(1,256*ell**3)


def salie_residues(n, ell, reading):
    """Use the real normalized Salié sum with both parameters fixed to 1."""
    v = pow(n,-1,ell)
    M = n*ell
    with ctx.workprec(128+4*M.bit_length()):
        amplitude = 4*(arb(4*v)/ell).cos_pi()
        public = (arb(4*(1-n*v))/M).cos_pi()
        cosine = _ball(reading)/amplitude-public
        radius = _ball(salie_error(ell))/abs(amplitude)
        lo, hi = cosine-radius, cosine+radius
        inv_two = pow(2,-1,ell)
        residues = []
        for r in range(ell):
            left,right = ((arb(2*(r+j))/ell).cos_pi() for j in (0,1))
            # The unique cell containing 1/2 has an interior cosine minimum.
            goes_below = 2*r+1 == ell
            if not ((left < lo and right < lo) or
                    (left > hi and right > hi and (not goes_below or -1 > hi))):
                residues.append((-n*r*inv_two) % ell)
                if len(residues) > 4:
                    return ()
        return tuple(residues)


def split_short_salie(n, read):
    """Split from S_M(1,1)/G_M at the small prime multiples of n."""
    return _split_short(n,read,salie_error,salie_residues)
