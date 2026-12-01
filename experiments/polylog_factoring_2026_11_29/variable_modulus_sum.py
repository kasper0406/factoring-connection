"""Weighted factor sums with shared baby steps over different prime-square moduli."""

from bisect import bisect_left
from dataclasses import dataclass
from math import gcd, isqrt
from secrets import randbelow

from batched_lehman_levels import partial_collision_factor, split_from_multiple
from coupled_divisor_blocks import integer_roots


def floor_root(x, degree):
    low, high = 0, 1 << ((x.bit_length()+degree-1)//degree)
    while low < high:
        mid = (low+high+1)//2
        if mid**degree <= x:
            low = mid
        else:
            high = mid-1
    return low


def prime_band(low, high):
    """Odd primes in the closed interval. Setup costs soft-O(high)."""
    if high < 3:
        return []
    mask = bytearray(b'\x01') * (high + 1)
    for d in range(2, isqrt(high) + 1):
        if mask[d]:
            mask[d*d::d] = bytes((high-d*d)//d + 1)
    return [d for d in range(max(3, low | 1), high + 1, 2) if mask[d]]


def square_roots_lifted(value, ell, draw):
    """Roots of a unit modulo the square of an odd prime, by Tonelli and Hensel."""
    a = value % ell
    if pow(a, (ell-1)//2, ell) != 1:
        return ()
    odd = ell - 1
    twos = (odd & -odd).bit_length() - 1
    odd >>= twos
    root = pow(a, (odd+1)//2, ell)
    if twos > 1:
        z = 1 + draw(ell-1)
        while pow(z, (ell-1)//2, ell) == 1:
            z = 1 + draw(ell-1)
        c = pow(z, odd, ell)
        t = pow(a, odd, ell)
        while t != 1:
            i, u = 0, t
            while u != 1:
                i += 1
                u = u*u % ell
            b = pow(c, 1 << (twos-i-1), ell)
            root = root*b % ell
            c = b*b % ell
            t = t*c % ell
            twos = i
    correction = ((value-root*root)//ell) * pow(2*root, -1, ell) % ell
    root += ell * correction
    return root, ell*ell-root


@dataclass
class Work:
    primes: int = 0
    active_moduli: int = 0
    runs: int = 0
    levels: int = 0
    width: int = 0
    trials: int = 0
    order_checks: int = 0
    alignment_powers: int = 0
    giants: int = 0
    matches: int = 0
    polynomial_degree: int = 0
    cause: str = 'inconclusive'
    witness: int = 0


def plan_runs(n, low, high, draw, work, weight=1):
    s_min = 1 + isqrt(4*weight*n - 1)
    s_max = isqrt((9*n)//2) if weight == 1 else isqrt(2*n*(1+weight)**2)
    plan = []
    for ell in prime_band(low, high):
        work.primes += 1
        if n % ell == 0:
            return ell, []
        if weight % ell == 0:
            continue
        stride = ell*ell
        runs = []
        for root in square_roots_lifted(4*weight*n, ell, draw):
            first = s_min + (root-s_min) % stride
            if first <= s_max:
                count = 1 + (s_max-first)//stride
                runs.append((first, count))
                work.runs += 1
                work.levels += count
        if runs:
            plan.append((ell, runs))
    work.active_moduli = len(plan)
    return None, plan


def power_range(base, plan, lo, hi, n, work):
    for i in range(lo, hi):
        ell = plan[i][0]
        base = pow(base, ell*ell, n)
    work.alignment_powers += hi - lo
    return base


def complement_bases(base, plan, lo, hi, n, work):
    """At leaf i, omit exactly ell_i squared from the product exponent."""
    if hi - lo == 1:
        yield base, plan[lo]
        return
    mid = (lo+hi)//2
    left = power_range(base, plan, mid, hi, n, work)
    yield from complement_bases(left, plan, lo, mid, n, work)
    right = power_range(base, plan, lo, mid, n, work)
    yield from complement_bases(right, plan, mid, hi, n, work)


def gap_factor(n, low, high, draw=randbelow, *, weight=1):
    """Proper factor or None, for n=p*q, odd primes p<q<=2p.

    A listed odd prime dividing p-weight*q (in either orientation) guarantees success. Other inputs under the
    semiprime promise can yield incidental factors or None. Random draws must
    be independent and uniform in range(k) for the expected-time bound.
    """
    if n < 15 or n % 2 == 0 or not 1 <= low <= high < n or weight < 1:
        raise ValueError('require an odd distinct semiprime, positive weight and 1 <= low <= high < n')
    work = Work()
    factor, plan = plan_runs(n, low, high, draw, work, weight)
    if factor:
        work.cause = 'modulus divides input'
        return factor, work
    if not plan:
        return None, work
    longest = max(count for _, runs in plan for _, count in runs)
    work.width = min(longest, 1 + isqrt(work.levels - 1))
    while True:
        base = 1 + draw(n-1)
        work.trials += 1
        factor = gcd(base, n)
        if factor > 1:
            work.cause = 'sample gcd'
            return factor, work
        ratio = power_range(base, plan, 0, len(plan), n, work)
        babies = [(1, 0)]
        value = 1
        for j in range(1, work.width):
            value = value*ratio % n
            work.order_checks += 1
            factor = gcd(value-1, n)
            if factor == n:
                factor = split_from_multiple(n, ratio, j)
                if factor:
                    work.cause = 'order multiple'
                    return factor, work
                break
            if factor > 1:
                work.cause = 'local repeat'
                return factor, work
            babies.append((value, j))
        else:
            break

    powers = [baby for baby, _ in babies]
    babies.sort()
    unmatched = []
    step = pow(ratio, -work.width, n)
    for local, (ell, runs) in complement_bases(base, plan, 0, len(plan), n, work):
        for first, count in runs:
            value = pow(local, 1+weight*n-first, n)
            for offset in range(0, count, work.width):
                work.giants += 1
                pos = bisect_left(babies, (value, -1))
                if pos < len(babies) and babies[pos][0] == value:
                    work.matches += 1
                    k = offset + babies[pos][1]
                    if k < count:
                        s = first + ell*ell*k
                        for d in sorted(integer_roots(1, -s, weight*n)):
                            if 1 < d < n and n % d == 0:
                                work.cause = 'square witness'
                                work.witness = ell
                                return d, work
                elif weight != 1:
                    unmatched.append(value)
                value = value*step % n
    if unmatched:
        factor, cause, work.polynomial_degree = partial_collision_factor(
            n, ratio, powers, unmatched)
        if factor:
            work.cause = cause
            return factor, work
    return None, work


def weighted_search(n, low, high, max_weight, draw=randbelow):
    """Try t=1,...,max_weight, stopping at the first certified proper divisor."""
    if max_weight < 1:
        raise ValueError('require a positive maximum weight')
    ledger = []
    for weight in range(1, max_weight+1):
        factor, work = gap_factor(n, low, high, draw, weight=weight)
        ledger.append(work)
        if factor:
            return factor, ledger
    return None, ledger


def balanced_search(n, draw=randbelow):
    """The N-only search with a dyadic prime band and a cubic-log weight bound."""
    if n < 15:
        raise ValueError('require a product of distinct odd primes')
    low = floor_root(n-1, 6) + 1
    return weighted_search(n, low, 2*low, n.bit_length()**3, draw)
