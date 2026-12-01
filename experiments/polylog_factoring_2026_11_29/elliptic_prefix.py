"""Evaluate two consecutive elliptic prefix determinants and find their first common zero."""
from math import gcd, isqrt

from flint import fmpz_mod_poly_ctx


def transition(i, lam):
    # First row of the companion taking (D_i, D_{i-1}) to (D_{i+1}, D_i).
    return 4 * (i + 1)**2 * (1 + lam), -4 * i * (i + 1) * (2 * i + 1)**2 * lam


def prefix_pair(n, lam, r):
    """Return (D_{r+1}, D_r) with a polynomial block and monic multipoint evaluation."""
    if r < 0:
        raise ValueError("expected a nonnegative prefix length")
    steps = r + 1
    width = isqrt(steps)
    count = steps // width
    ring = fmpz_mod_poly_ctx(n)
    variable = ring.gen()

    def block(lo, hi):
        if hi - lo == 1:
            a, b = transition(variable + lo, lam)
            return a, b, ring.one(), ring.zero()
        mid = (lo + hi) // 2
        a, b, c, d = block(lo, mid)
        e, f, g, h = block(mid, hi)
        return e*a + f*c, e*b + f*d, g*a + h*c, g*b + h*d

    points = [i * width for i in range(count)]
    columns = [p.multipoint_evaluate(points) for p in block(0, width)]
    now, prev = 1, 0
    for a, b, c, d in zip(*columns):
        now, prev = (int(a)*now + int(b)*prev) % n, (int(c)*now + int(d)*prev) % n
    for i in range(count * width, steps):
        a, b = transition(i, lam)
        now, prev = (a*now + b*prev) % n, now
    return now, prev


def first_threshold(n, lam):
    """Input contract: n is odd and composite, and the Legendre curve is smooth mod n."""
    if n < 9 or n % 2 == 0 or gcd(n, lam * (lam - 1)) != 1:
        raise ValueError("expected a smooth curve over an odd composite modulus")
    low, high = 0, 1
    while gcd(n, *prefix_pair(n, lam, high)) == 1:
        low, high = high, 2 * high
    while high - low > 1:
        mid = (low + high) // 2
        if gcd(n, *prefix_pair(n, lam, mid)) > 1:
            high = mid
        else:
            low = mid
    for candidate in (high, 2 * high + 1):
        divisor = gcd(n, candidate)
        if 1 < divisor < n:
            return high, divisor
    raise ArithmeticError("no proper divisor at threshold")
