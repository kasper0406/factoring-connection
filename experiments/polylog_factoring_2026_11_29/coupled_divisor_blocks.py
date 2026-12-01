"""Find divisors in a public interval using a real bound and a dyadic inverse lift."""

from dataclasses import dataclass
from fractions import Fraction
from math import ceil, floor, isqrt


@dataclass
class Work:
    nodes: int = 0
    levels: int = 0
    empty_leaves: int = 0
    singletons: int = 0


def slopes(value, max_denominator):
    """Continued-fraction approximations, including both nearest unit-denominator choices."""
    num, den = value.numerator, value.denominator
    a, b, c, d = 0, 1, 1, 0
    yield num // den + 1, 1
    while den:
        k, rem = divmod(num, den)
        a, b, c, d = c, d, a + k * c, b + k * d
        if d > max_denominator:
            break
        yield c, d
        num, den = den, rem


def integer_roots(a, b, c):
    if a == 0:
        if b and (-c) % b == 0:
            yield (-c) // b
        return
    disc = b*b - 4*a*c
    if disc < 0:
        return
    root = isqrt(disc)
    if root*root == disc:
        for num in {-b - root, -b + root}:
            if num % (2*a) == 0:
                yield num // (2*a)


def block_lines(n, start, step, length):
    """Compute the tight integer-level range over candidate indices 0 through length."""
    stop = start + step * length
    square_step = step * step
    e0 = n * pow(start, -1, square_step) % square_step
    a = -n * pow(start, -1, step)**2 % step
    secant = -(Fraction(n, start * stop) + a) / step
    best = None

    for p, q in slopes(secant, length):
        # For T(x)=q*z(x)-p*x, the forward difference is nonnegative
        # exactly when (-step*p-q*a)*d*(d+step) >= q*n.
        coefficient = -step*p - q*a
        lo, hi = 0, length
        while lo < hi:
            mid = (lo + hi) // 2
            d = start + step * mid
            if coefficient * d * (d + step) >= q*n:
                hi = mid
            else:
                lo = mid + 1

        def level(x):
            d = start + step * x
            return (q * (Fraction(n, d) - e0 - step*a*x)) / square_step - p*x

        first = ceil(level(lo))
        last = floor(max(level(0), level(length)))
        candidate = (last - first + 1, q, p, first, last)
        if best is None or candidate < best:
            best = candidate
        if last < first:
            break

    _, q, p, first, last = best
    return e0, a, q, p, first, last


def divisors_in_block(n, low, high, split="residue", max_levels=4):
    """Return all divisors in [low,high] of an odd n, plus reproducible operation counts."""
    if n < 3 or n % 2 == 0 or not (1 <= low <= high <= n):
        raise ValueError("require an odd n >= 3 and 1 <= low <= high <= n")
    if split not in ("residue", "location") or max_levels < 1:
        raise ValueError("invalid splitting strategy or level limit")

    first = low if low % 2 else low + 1
    work = Work()
    result = set()
    stack = [(first, 2, (high - first)//2)] if first <= high else []
    while stack:
        start, step, length = stack.pop()
        work.nodes += 1
        if length == 0:
            work.singletons += 1
            if n % start == 0:
                result.add(start)
            continue
        e0, a, q, p, first_level, last_level = block_lines(n, start, step, length)
        count = last_level - first_level + 1
        if count == 0:
            work.empty_leaves += 1
        elif count <= max_levels:
            work.levels += count
            slope = step*a*q + step*step*p
            for level in range(first_level, last_level + 1):
                intercept = q*e0 + step*step*level
                for x in integer_roots(step*slope, start*slope + step*intercept,
                                       start*intercept - q*n):
                    d = start + step*x
                    if 0 <= x <= length and n % d == 0:
                        result.add(d)
        elif split == "residue":
            stack.append((start + step, 2*step, (length - 1)//2))
            stack.append((start, 2*step, length//2))
        else:
            half = length//2
            stack.append((start + step*(half + 1), step, length - half - 1))
            stack.append((start, step, half))

    return sorted(result), work
