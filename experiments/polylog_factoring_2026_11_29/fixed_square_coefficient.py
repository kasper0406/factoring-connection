"""Reductions using the coefficient of X in the folded integer theta polynomial."""

from fractions import Fraction
from importlib import import_module
from math import gcd, isqrt, prod
from sympy import nextprime

if __package__:
    from .square_code import prime_power
else:
    from square_code import prime_power


def multiplier(n, a):
    """Positive odd c < 2n with c*(2a)^2 = 1 modulo n."""
    c = pow(2*a, -2, n)
    return c if c % 2 else c+n


def split_monic(n, coefficient):
    """Split a product of two distinct odd prime powers using C modulo n."""
    if coefficient*(coefficient+4) % n:
        return None
    d = gcd(coefficient, n)
    return d if 1 < d < n else None


def auxiliary_powers(n, count, minimum):
    """Known distinct odd prime powers coprime to n, each at least minimum."""
    base = 2
    powers = []
    while len(powers) < count:
        base = int(nextprime(base))
        if n % base:
            power = base
            while power < minimum:
                power *= base
            powers.append((base, power))
    return powers


class TrianglePadding:
    """Turn two approximate coefficient queries into one signed half count.

    For the factoring reduction scale=n. Other scales require proving that
    both sample positions stay in the desired affine cell for every root.
    """

    def __init__(self, n, scale=None):
        self.n = n
        self.scale = n if scale is None else scale
        self.t = self.scale.bit_length()+4
        self.powers = auxiliary_powers(n, self.t+1, 128*(self.t+1)*self.scale)
        self.main_prime, self.main = self.powers[0]
        self.modulus = n * prod(q for _, q in self.powers)
        self.offset = sum(self.modulus//q for _, q in self.powers[1:])

    def _position(self, k, offset):
        denominator = 8*self.scale
        numerator = (8*(k % self.scale)+offset)*self.main
        d = (numerator+denominator-1)//denominator
        return d + int(d % self.main_prime == 0)

    def sample(self, alpha, d, read):
        M = self.modulus
        a = (alpha*(M//self.n) + d*(M//self.main) + self.offset) % M
        return Fraction(-read(M, a), multiplier(M, a)*M)

    def wave(self, alpha, k, read):
        """Use read(M,a) with additive error <= cM in the integer coefficient."""
        left, right = (self._position(k, offset) for offset in (1, 3))
        difference = self.sample(alpha, left, read)-self.sample(alpha, right, read)
        return round(difference*self.main / (4*(right-left)*(1 << self.t)))

    def discrepancy(self, limit, read, alpha=1):
        """Return n*#{[alpha*h]_n <= limit} - limit*|H_n| for scale=n."""
        if self.scale != self.n or not 0 <= limit < self.n:
            raise ValueError("expected scale=n and a canonical cutoff")
        terms = 2*self.n.bit_length()+2
        total = 0
        step = 1
        for _ in range(terms):
            total = 2*total + self.wave(alpha*step % self.n, step*limit % self.n, read)
            step = 2*step % self.n
        return round(Fraction(self.n*total, 1 << (terms+1)))

    def split(self, read):
        n = self.n
        count = n-self.discrepancy(1, read)
        if count < 4:
            return None
        low, high = 2, n-2
        while low < high:
            mid = (low+high)//2
            if self.discrepancy(mid, read) + count*mid >= 2*n:
                high = mid
            else:
                low = mid+1
        d = gcd(low-1, n)
        if low*low % n != 1 or not 1 < d < n:
            raise ArithmeticError("coefficient readings produced an invalid root")
        return d


def factor_from_coefficients(n, make_reader):
    """Factor a positive integer relative to a fixed-coefficient approximation."""
    if n < 1:
        raise ValueError("expected a positive integer")
    factors = {}
    while n % 2 == 0:
        n //= 2
        factors[2] = factors.get(2, 0)+1
    pending = [n] if n > 1 else []
    while pending:
        current = pending.pop()
        pure = prime_power(current)
        if pure:
            p, e = pure
            factors[p] = factors.get(p, 0)+e
        else:
            pad = TrianglePadding(current)
            divisor = pad.split(make_reader(pad))
            if divisor is None:
                raise ArithmeticError("missing nontrivial root")
            pending.extend((divisor, current//divisor))
    return dict(sorted(factors.items()))


def count_subsets(weights, target, make_reader):
    """One noisy integer coefficient counts subsets exactly on a factored modulus."""
    if not weights or min(weights) < 1:
        raise ValueError("expected nonempty positive weights")
    total = sum(weights)
    if not 0 <= target <= total:
        return 0
    # Exactly two marked zero signed totals correspond to each target subset.
    marked = [*weights, abs(total-2*target)]
    signs = 1 << len(marked)
    length = 8*(sum(marked)+1)
    scale = 256*signs**2*length
    components = auxiliary_powers(1, len(marked), 128*len(marked)*scale)
    n = prod(q for _, q in components)
    a = 0
    for weight, (p, q) in zip(marked, components):
        v = q*weight//length
        v += int(v % p == 0)
        a += v*(n//q)
    pad = TrianglePadding(n, scale)
    # A displacement of -1/(8*signs*length) isolates the zero-total multiplicity.
    d = pad._position(-32*signs, 1)
    reading = pad.sample(a % n, d, make_reader(pad, components))
    moment = (signs-reading/(1 << pad.t)) * Fraction(length, 4)
    zero_count = round(8*signs*(moment-round(moment)))
    return zero_count//2


def _square_roots(n, low, high, square):
    lattice = import_module("experiments.polylog_factoring_2026_11_27.lattice_window")
    return lattice.interval_square_roots(n, low, high, square)


def split_monic_hint(n, low, high, residue=0, stride=1):
    """Find the factor when C belongs to a short known arithmetic progression."""
    if stride <= 0:
        raise ValueError("expected a positive stride")
    d = gcd(stride, n)
    if 1 < d < n:
        return d
    if d == n:
        return split_monic(n, residue)
    low = max(0, low)
    high = min(2*n-1, high)
    k0 = -((residue-low)//stride)
    k1 = (high-residue)//stride
    if k1 < k0:
        return None
    inv = pow(stride, -1, n)
    offset = (residue+2)*inv % n
    for y in _square_roots(n, offset+k0, offset+k1, 4*inv**2 % n):
        d = split_monic(n, residue+stride*(y-offset))
        if d:
            return d
    return None


def local_estimate(n, a):
    """Two-prime-power promise. Return a proper divisor or normalized estimate."""
    a %= n
    if gcd(a, n) != 1:
        raise ValueError("expected a unit witness")
    width = max(1, isqrt(n)//8)
    middle = n//2
    for low, high in ((0, width), (middle-width, middle+1+width)):
        for y in _square_roots(n, low, high, a*a % n):
            if y % n not in (a, n-a):
                d = gcd(y-a, n)
                if 1 < d < n:
                    return d, None
    return None, Fraction(n-4*min(a, n-a), n)
