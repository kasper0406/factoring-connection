"""Regression checks and a matched comparison of residue and interval splitting."""

from fractions import Fraction
from math import ceil, comb, factorial, floor, isqrt, prod
from random import Random

from coupled_divisor_blocks import block_lines, divisors_in_block


def check_small():
    rng = Random(71931)
    checks = 0
    for n in range(3, 1000, 2):
        intervals = [(1, n)]
        low, high = sorted(rng.choices(range(1, n + 1), k=2))
        intervals.extend([(low, high), (low, low)])
        for low, high in intervals:
            expected = [d for d in range(low, high + 1) if n % d == 0]
            for split in ("residue", "location"):
                got, _ = divisors_in_block(n, low, high, split)
                assert got == expected, (n, low, high, split)
            checks += 1
    print(f"Exact-divisibility comparison on {checks} small intervals (both search orders)")


def check_ranges():
    rng = Random(7501)
    for _ in range(300):
        n = rng.randrange(3, 10**9, 2)
        step = 1 << rng.randrange(1, 8)
        start = rng.randrange(1, 50000, 2)
        length = rng.randrange(1, 65)
        e0, a, q, p, first, last = block_lines(n, start, step, length)
        curve = [(Fraction(n, start + step*x) - e0 - step*a*x) / step**2
                 for x in range(length + 1)]
        values = [q*z - p*x for x, z in enumerate(curve)]
        assert first == ceil(min(values))
        assert last == floor(max(values))
        t = length // 2
        if t:
            gap = (values[0] + values[2*t]) / 2 - values[t]
            product = start * (start + step*t) * (start + 2*step*t)
            assert gap == Fraction(q*n*t*t, product)
        t = length // 3
        if t:
            quadratic = rng.choice((-2, -1, 1, 2))
            scale = rng.choice((q, max(1, start**3 // n)))
            y = [scale * curve[j*t] - quadratic*(j*t)**2 for j in range(4)]
            product = start * (start + step*t) * (start + 2*step*t)
            assert y[2] - 2*y[1] + y[0] == 2*t*t*(Fraction(scale*n, product) - quadratic)
            assert y[3] - 3*y[2] + 3*y[1] - y[0] == Fraction(
                -6 * scale * n * step * t**3, product * (start + 3*step*t))
        for order in range(2, min(6, length) + 1):
            stride = length // order
            diff = sum((-1)**(order-j) * comb(order, j) * curve[j*stride]
                       for j in range(order + 1))
            denom = prod(start + j*step*stride for j in range(order + 1))
            assert diff == Fraction((-1)**order * factorial(order) * n
                                    * step**(order-2) * stride**order, denom)
    print("Exact level endpoints and finite differences through order six checked")


def next_prime(value):
    candidate = value | 1
    while any(candidate % d == 0 for d in range(3, isqrt(candidate) + 1, 2)):
        candidate += 2
    return candidate


def compare():
    rng = Random(29112026)
    print("operand bits  windows  hits     residue nodes/levels    location nodes/levels")
    for bits in (12, 16, 20, 24, 28, 32):
        size = 1 << bits
        totals = {s: [0, 0] for s in ("residue", "location")}
        hits = windows = 0
        for _ in range(4):
            p = next_prime(rng.randrange(5*size//8, 3*size//4))
            q = next_prime(rng.randrange(7*size//8, 15*size//16))
            n = p*q
            root = isqrt(n)
            width = isqrt(root)
            # Eight public windows on a regularly spaced grid, plus one hit
            # control. Only the selection of the control uses a known factor.
            starts = [root*(32 + 2*i)//48 - width + 1 for i in range(8)]
            starts.append((p//width)*width)
            for low in starts:
                high = min(root, low + width - 1)
                expected = [d for d in range(low, high + 1) if n % d == 0]
                for strategy, total in totals.items():
                    got, work = divisors_in_block(n, low, high, strategy)
                    assert got == expected
                    total[0] += work.nodes
                    total[1] += work.levels
                windows += 1
                hits += bool(expected)
        print(f"{bits:12} {windows:8} {hits:5} {str(totals['residue']):>24} {str(totals['location']):>24}")


def check_rational_slopes():
    p = 2**61 - 1
    # The first partner was deliberately chosen near 3*p/2 for a positive control.
    examples = [(p * 3458764513820540933, [p]),
                ((2**255 - 19) * (2**256 - 2**32 - 977), [])]
    for n, expected in examples:
        center = isqrt(2*n // 3)
        radius = isqrt(isqrt(n)) // 2
        factors, work = divisors_in_block(n, center - radius, center + radius)
        assert factors == expected and work.nodes == 1
        print(f"{n.bit_length()}-bit input, {2*radius+1} integers, "
              f"{work.levels} quadratic tests, divisors {factors}")


if __name__ == "__main__":
    check_small()
    check_ranges()
    compare()
    check_rational_slopes()
