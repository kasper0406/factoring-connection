"""Exact counts of positive modular squares in a residue prefix and an input interval."""

from math import isqrt

from src.analytic.ladder import floor_sum_linear


def _choose_chart(n, c, start):
    """Choose a rational slope and the largest certified span among its convergents."""
    numerator, denominator = 2 * c * start, n
    old_a, a = 0, 1
    old_q, q = 1, 0
    best_span = -1
    while denominator:
        digit, remainder = divmod(numerator, denominator)
        old_a, a = a, digit * a + old_a
        old_q, q = q, digit * q + old_q
        if c * q**3 > n:
            break
        mismatch = abs(2 * c * start * q - a * n)
        curvature = c * q
        span = (isqrt(mismatch**2 + 8 * curvature * n) - mismatch) // (2 * curvature)
        if span > best_span:
            best_span, best_a, best_q = span, a, q
        numerator, denominator = denominator, remainder
    return best_span, best_a, best_q


def _class_count(lower, upper, residue, modulus):
    if lower > upper:
        return 0
    return (upper - residue) // modulus - (lower - 1 - residue) // modulus


def _chart_floor_sum(n, c, start, span, a, q, shift):
    """Sum floor((c*x*x-shift)/n) over the span+1 points of a certified chart."""
    constant = q * (c * start**2 - shift)
    linear = 2 * c * start * q - a * n
    quadratic = c * q
    baseline = constant // n
    total = floor_sum_linear(span + 1, q, a, baseline)
    inverse = pow(a, -1, q) if q > 1 else 0
    for level in range(baseline - 1, baseline + 3):
        # An integer y on q*y-a*t=level exists precisely on this progression.
        residue = -inverse * level % q
        # Actual cap misses the line where quadratic*t^2+linear*t+constant < n*level.
        discriminant = linear**2 - 4 * quadratic * (constant - n * level + 1)
        missed = 0
        if discriminant >= 0:
            radius = isqrt(discriminant)
            lower = -((linear + radius) // (2 * quadratic))
            upper = (radius - linear) // (2 * quadratic)
            missed = _class_count(max(0, lower), min(span, upper), residue, q)
        if level > baseline:
            total += _class_count(0, span, residue, q)
        total -= missed
    return total


def square_prefix_count(n, limit, *, coefficient=1, start=1, stop=None):
    """Count x in [start,stop) with 1 <= coefficient*x^2 mod n <= limit.

    By default the interval is the positive half-input system of an odd modulus.
    The optional interval is bounded by [0,n). No factorization is used.
    """
    if n < 3 or n % 2 == 0 or not 0 <= limit < n:
        raise ValueError("expected an odd modulus and a canonical cutoff")
    stop = (n + 1) // 2 if stop is None else stop
    if not 0 <= start <= stop <= n:
        raise ValueError("expected an ordered input interval inside [0,n)")
    c = coefficient % n
    if not c or not limit:
        return 0
    total = 0
    while start < stop:
        span, a, q = _choose_chart(n, c, start)
        span = min(span, stop - start - 1)
        total += _chart_floor_sum(n, c, start, span, a, q, 1)
        total -= _chart_floor_sum(n, c, start, span, a, q, limit + 1)
        start += span + 1
    return total


def monic_tangent(n, limit):
    """Drop-in parity evaluator for the monic factoring reduction."""
    return square_prefix_count(n, limit) % 2
