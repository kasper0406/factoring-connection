"""Reciprocal theta coefficients and reductions using positive Fourier mass."""
from fractions import Fraction
from functools import lru_cache
from importlib import import_module
from math import gcd, isqrt, prod
from random import SystemRandom

from mpmath import mp
from flint import arb, ctx

if __package__:
    from .fixed_square_coefficient import auxiliary_powers, _square_roots
    from .square_code import prime_power
else:
    from fixed_square_coefficient import auxiliary_powers, _square_roots
    from square_code import prime_power


def secant_mass(n, a, roots, bits=100):
    """n^2 times the normalized first coefficient at (2a)^2; factored control."""
    with mp.workprec(bits+2*n.bit_length()):
        return +sum(1/mp.sinpi(mp.mpf(abs(n-2*(a*h % n)))/(2*n))**2 for h in roots)


def pole_indicator(n, a, distortion, approximate_mass):
    """Gate an approximate n^2*A((2a)^2) on the original two-prime modulus."""
    a %= n
    if 4*min(a, n-a) > n or gcd(a,n) != 1:
        return 0
    return int(approximate_mass(n,a) > 32*distortion)


def split_from_mass(n, distortion, approximate_mass, rng=None):
    """Split two odd prime powers via the multiplicative first-moment oracle."""
    if n < 3 or n % 2 == 0 or not isinstance(distortion,int) or distortion < 1:
        raise ValueError("expected odd n and positive integer distortion")
    if prime_power(n) is not None:
        return None
    for d in range(3,min(32768*distortion,isqrt(n))+1,2):
        if n % d == 0:
            return d
    recovery = import_module("experiments.polylog_factoring_2026_11_27.quarter_fourier_recovery")
    rng = SystemRandom() if rng is None else rng
    threshold = Fraction(1,128*distortion)
    error = threshold**2/8
    confidence = (20*(2*n-1)).bit_length()
    count = int(2*len(recovery.shells(n))**2*confidence/error**2)
    def flag(a):
        return pole_indicator(n,a,distortion,approximate_mass)
    with mp.workprec(n.bit_length()+count.bit_length()+128):
        while True:
            d,_ = recovery.recover(n,flag,rng,threshold,1,count,precise=True)
            if d is not None:
                return d


def local_mass(n, a, distortion):
    """Factor or approximate the two-prime secant mass within integer distortion >= 2."""
    if not isinstance(distortion, int) or distortion < 2 or gcd(a,n) != 1:
        raise ValueError("expected integer distortion >=2 and a unit")
    known = 2*a % n
    width = min(n-1, (2*n+distortion-1)//distortion)
    for x in _square_roots(n, 1, width, known**2 % n):
        if x % 2 and x not in (known,n-known):
            d = gcd(x-known,n)
            if 1 < d < n:
                return d, None
    nearest = abs(n-2*(a % n))
    public_lower = max(Fraction(1),Fraction(n*n,4*nearest**2))
    return None, 2*distortion*(public_lower+1)


def partition_instance(weights, target, power=1):
    """Known-factor instance encoding Subset Sum in a positive coefficient."""
    if not weights or min(weights) < 1 or not 0 <= target <= sum(weights) or power < 1:
        raise ValueError("expected positive weights, an in-range target and positive power")
    total = sum(weights)
    marked = [*weights, abs(total-2*target)]
    length = 8*(sum(marked)+1)
    size = len(marked) + length.bit_length() + 12
    precision = 4*size**power
    parts = auxiliary_powers(1, len(marked)+1, (1 << precision)*len(marked)*length)
    n = prod(q for _,q in parts)
    main = parts[0][1]
    a = (n//main)*(main//2)
    for weight, (p,q) in zip(marked, parts[1:]):
        v = q*weight//length
        v += int(v % p == 0)
        a += (n//q)*v
    # In a NO instance, every term is at most length^2, up to roundoff-free slack.
    return n, a % n, parts, (1 << len(parts))*length**2, precision


class PaddedMoment:
    """Use one known prime power for all location queries on an odd target."""
    def __init__(self, n):
        self.n = n
        self.base, self.q = auxiliary_powers(n, 1, 256*n)[0]
        self.modulus = n*self.q
        self.k = 32*(self.modulus.bit_length()+2)

    def witness(self, center):
        n, q = self.n, self.q
        # Round q*(1/2-center/n) modulo q to a nearby unit.
        d = (q*(n-2*(center % n))+n)//(2*n)
        d += int(d % self.base == 0)
        return (q+n*d) % self.modulus

    def native_log(self, modulus, a, k):
        """Evaluate a promised reading by lattice searches on n, with growing radius."""
        n,q = self.n,self.q
        if modulus != self.modulus or k != self.k:
            raise ValueError("expected the padded modulus and moment")
        d = a*pow(n,-1,q) % q
        center = round(Fraction(n*(q-2*d),2*q)) % n
        if self.witness(center) != a:
            raise ValueError("expected a location query from this padding")
        radius = max(1,isqrt(n)//8)
        while True:
            roots = list(_square_roots(n,center-radius,center+radius,1))
            if roots:
                minimum = min(abs(modulus-2*((q*h+n*d) % modulus)) for h in roots)
                with ctx.workprec(2*(modulus.bit_length()+k.bit_length()+20)):
                    z = -2*k*arb(minimum).log()/arb(2).log()
                    return int(z.mid().floor().unique_fmpz())+1
            radius *= 2

    def split(self, read_log):
        """read_log(M,a,k) estimates log2 of the UNnormalized positive coefficient.

        Allowed additive log error is bit_length(M) (factor at least M).
        Calls use a single M and k. Input must have at least two odd prime bases.
        """
        n = self.n
        def mixed(x):
            return x % n not in (1,n-1) and (x*x-1) % n == 0

        @lru_cache(None)
        def distance(x):
            x %= n
            if x*x % n == 1:
                return 0
            z = read_log(self.modulus, self.witness(x), self.k)
            if z >= 0:
                return 0
            with ctx.workprec(2*(self.modulus.bit_length()+abs(z).bit_length()+20)):
                y = arb(2)**(arb(-z)/(2*self.k))/(2*self.q)
                if not y.rad() < 1/8:
                    raise ArithmeticError("distance estimate exceeds the log-reading range")
                return int(y.mid().floor().unique_fmpz())

        def local(x, radius):
            for y in range(x-radius,x+radius+1):
                if mixed(y):
                    return gcd(y-1,n)
            return None

        short = local(0, 64)
        if short:
            return short
        for j in reversed(range(5, n.bit_length())):
            width = 1 << j
            for part in range(32):
                x = width + part*(width//32)
                if 2*x > n:
                    break
                if mixed(x):
                    return gcd(x-1,n)
                estimate = distance(x)
                if 8*(estimate+2) >= x-1:
                    continue
                for _ in range(n.bit_length()+2):
                    if estimate <= 32:
                        d = local(x, 40)
                        if d:
                            return d
                        break
                    left, right = (x-estimate) % n, (x+estimate) % n
                    x = min((left,right), key=distance)
                    estimate = distance(x)
        raise ArithmeticError("no mixed root recovered within the moment promise")


def split_from_coarse_radii(n, radius, ratio):
    """Use integer d_x <= radius(x) <= ratio*d_x, with d_x distance to H_n."""
    def certified(x):
        x %= n
        if x not in (1,n-1) and x*x % n == 1:
            return gcd(x-1,n)
        return None

    def scan(low, high):
        for y in range(low,high+1):
            d = certified(y)
            if d:
                return d
        return None

    found = scan(2,min(n//2,64*ratio))
    if found:
        return found
    @lru_cache(None)
    def read(x):
        return 0 if x*x % n == 1 else radius(x)

    for j in reversed(range(n.bit_length())):
        width = 1 << j
        increment = max(1,width//(32*ratio))
        for x in range(width,min(2*width,n//2+1),increment):
            span = read(x)
            if 4*span >= x-1:
                continue
            while span > 16*ratio:
                step = span//(8*ratio)
                points = [v % n for v in range(x-span,x+span+1,step)]
                y = min(points,key=read)
                new_span = read(y)
                if new_span*2 > span:
                    raise ArithmeticError("radius oracle failed its cover guarantee")
                x,span = y,new_span
            found = scan(x-span,x+span)
            if found:
                return found
    raise ArithmeticError("no mixed root under the given radius bound")


def split_with_order(pad, k, log_error, root_bound, read_log):
    """Choose the inverse moment order. root_bound bounds |H| on the padded modulus."""
    if min(k,root_bound)<1 or log_error<0:
        raise ValueError("expected positive order and root bound and nonnegative error")
    weight_bits = (4*root_bound-1).bit_length()
    exponent = (weight_bits+2*log_error+2*k-1)//(2*k)
    ratio = (2 << exponent)+2
    def radius(x):
        z = read_log(pad.modulus,pad.witness(x),k)
        with ctx.workprec(2*(pad.modulus.bit_length()+abs(z).bit_length()+32)):
            bound = arb(2)**(arb(weight_bits+log_error-z)/(2*k))/(2*pad.q)
            upper = int((bound+arb(1)/128).upper().ceil().unique_fmpz())
            return min(pad.n//2,upper)
    return split_from_coarse_radii(pad.n,radius,ratio)


def factor_from_moments(n, make_reader):
    """Factor a positive integer relative to the coarse positive-moment reading."""
    if n < 1:
        raise ValueError("expected a positive integer")
    answer = {}
    while n % 2 == 0:
        n //= 2
        answer[2] = answer.get(2,0)+1
    todo = [n] if n != 1 else []
    while todo:
        m = todo.pop()
        pure = prime_power(m)
        if pure:
            p,e = pure
            answer[p] = answer.get(p,0)+e
        else:
            pad = PaddedMoment(m)
            d = pad.split(make_reader(pad))
            todo.extend((d,m//d))
    return dict(sorted(answer.items()))


def outer_prefix(n, square, k, cutoff):
    """Certified rational interval for the unnormalized positive Fourier coefficient."""
    if not 1 <= cutoff < n or k < 1 or gcd(square,n) != 1:
        raise ValueError("expected a unit square index, positive moment, and cutoff below n")
    subtotal = sum((Fraction(2,x**(2*k)) for x in _square_roots(n,1,cutoff,square % n)
                    if x % 2), start=Fraction(0))
    return subtotal, subtotal+Fraction(2,(2*k-1)*cutoff**(2*k-1))
