"""Exact factor-assisted interval counts and decoding from noisy aggregate readings."""
from argparse import ArgumentParser
from ast import literal_eval
from fractions import Fraction
from math import atan2, ceil, cos, gcd, isqrt, pi, sqrt
from random import Random
from subprocess import run


def floor_sum(count, modulus, slope, offset):
    """Sum floor((slope*i+offset)/modulus) from i=0 to count-1."""
    total = 0
    while True:
        quotient, slope = divmod(slope, modulus)
        total += quotient * count * (count-1) // 2
        quotient, offset = divmod(offset, modulus)
        total += quotient * count
        count, offset = divmod(slope*count + offset, modulus)
        if count == 0:
            return total
        slope, modulus = modulus, slope


def semigroup_prefix(p, q, limit):
    if limit <= 0:
        return 0
    last, remainder = divmod(limit-1, p)
    return last+1 + floor_sum(last+1, q, p, remainder)


def odd_window_count(p, q, length):
    """Exact number of ordinary intervals with odd support, with p and q supplied."""
    n = p*q
    assert 0 <= length < n
    column = (pow(p, -1, q)*length) % q
    level = (length-column*p)//q
    apery = (q-column)*max(0, level) + column*max(0, level+p)
    return (2*apery - length - semigroup_prefix(p, q, length)
            - semigroup_prefix(p, q, length-p-q+1))


def locate_frequency(n, observe, largest_power):
    """Locate one sign of a frequency using even cosine observations."""
    cached = {}
    def read(lag):
        key = abs(lag) % n
        key = min(key, n-key)
        if key not in cached:
            cached[key] = max(-1.0, min(1.0, observe(key)))
        return cached[key]

    reference = 1
    while reference <= largest_power and abs(read(reference)) > 0.74:
        reference *= 2
    if reference > largest_power:
        return None, len(cached)
    sine = sqrt(1-read(reference)**2)
    ticks = 1024
    unwrapped = None
    for j in range(largest_power.bit_length()):
        h = 1 << j
        sine_h = (read(h-reference)-read(h+reference))/(2*sine)
        measured = round(ticks * atan2(sine_h, read(h))/(2*pi)) % ticks
        if unwrapped is None:
            unwrapped = measured
        else:
            turns = round(Fraction(2*unwrapped-measured, ticks))
            unwrapped = measured + ticks*turns
    return Fraction(n*unwrapped, ticks*largest_power), len(cached)


def density_location(n, observed_density, cutoff):
    largest_power = 1 << ((cutoff//2).bit_length()-1)
    def cosine(k):
        assert 0 <= k <= cutoff
        reading = min(0.5, max(0.0, observed_density(k)))
        return -cos(pi*sqrt(1-2*reading))

    approximation, calls = locate_frequency(n, cosine, largest_power)
    return approximation, calls, largest_power


def recover_from_density(n, observed_density):
    approximation, calls, largest_power = density_location(n, observed_density, n//4096)
    assert approximation is not None
    radius = ceil(Fraction(n, 16*largest_power)) + 1
    center = round(approximation)
    for candidate in range(center-radius, center+radius+1):
        factor = gcd(candidate, n)
        if 1 < factor < n:
            return factor, calls
    raise ValueError("No divisor in the guaranteed interval")


def recover_with_short_windows(n, observed_density, cutoff, gp):
    """Use PARI/GP for the fixed-degree modular small-root step."""
    estimate, calls, power = density_location(n, observed_density, cutoff)
    if estimate is None:
        centers = [0, n//2]
        radius = ceil(Fraction(n, 8*power)) + 2
    else:
        centers = [round(estimate)]
        radius = ceil(Fraction(n, 16*power)) + 1
    # Shorter intervals than the theorem allows keep the finite controls quick.
    max_half = max(1, isqrt(n)//32)
    blocks = []
    for near in centers:
        lower, last = near-radius, near+radius
        while lower <= last:
            upper = min(lower+2*max_half, last)
            middle = (lower+upper)//2
            blocks.append((middle, max(1, upper-middle)))
            lower = upper+1
    # PARI returns signed integer roots. All polynomial parameters are integers.
    for middle, bound in blocks:
        for sign in (-1, 1):
            polynomial = f"(x+({middle}))*(x+({middle+sign}))"
            result = run([gp, "-fq", "-s", "64M"],
                         input=f"print(zncoppersmith({polynomial},{n},{bound}))\n",
                         text=True, capture_output=True, check=True)
            if result.stderr:
                raise RuntimeError(result.stderr)
            for offset in literal_eval(result.stdout.strip()):
                factor = gcd(middle+offset, n)
                if 1 < factor < n:
                    return factor, calls, estimate is None
    raise ValueError("No verified divisor from the lattice search")


def binary_poly_gcd(left, right):
    """Polynomial gcd in F_2[X] with one bit per coefficient."""
    while right:
        while left.bit_length() >= right.bit_length():
            left ^= right << (left.bit_length()-right.bit_length())
        left, right = right, left
    return left


def check_explicit(p, q):
    n = p*q
    member = bytearray(n)
    for start in range(0, n, p):
        member[start::q] = bytes([1])*len(range(start, n, q))
    prefix = [0]
    for i in range(n):
        coefficient = member[i] - (member[i-1] if i else 0)
        prefix.append(prefix[-1]+abs(coefficient))
    inv = p*pow(p, -1, q)
    rotation = sum((prefix[i+1]-prefix[i]) << i for i in range(n))
    word = 0
    full_mask = (1 << n)-1
    for k in range(n):
        divisor = binary_poly_gcd((1 << n) | 1, word)
        complexity = n-(divisor.bit_length()-1)
        assert complexity == (p-1)*(k % p != 0) + (q-1)*(k % q != 0) + (k % 2)
        word ^= rotation
        rotation = ((rotation << 1) & full_mask) | (rotation >> (n-1))
        exact = odd_window_count(p, q, k)
        literal = sum((prefix[x+k+1]-prefix[x+1]) % 2 for x in range(n-k))
        assert literal == exact
        residue = (inv*k) % n
        assert abs(exact*n*n-2*residue*(n-residue)*(n-k)) <= 3*k*n*(n-k)
    return n


def main():
    parser = ArgumentParser()
    parser.add_argument("--gp", help="optional PARI/GP binary for short-window checks")
    gp = parser.parse_args().gp
    rng = Random(2026112803)
    small_primes = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
    widths = sum(check_explicit(p, q) for i, p in enumerate(small_primes)
                 for q in small_primes[i+1:])
    print(f"Exact numerator, 3k/N bound and binary recurrence length across {widths} widths on 45 semiprimes")
    # Mersenne primes give reproducible high-bit inputs. p and q are confined
    # to the reference evaluator and post-recovery assertion.
    for a, b in [(17, 19), (31, 61), (61, 127), (127, 521)]:
        p, q = (1 << a)-1, (1 << b)-1
        n = p*q
        def observed(k):
            exact = Fraction(odd_window_count(p, q, k), n-k)
            return float(exact) + rng.choice((-1, 1))*0.001
        factor, calls = recover_from_density(n, observed)
        assert factor in (p, q)
        print(f"Exact factor-assisted counts with noise at {n.bit_length()} bits: "
              f"{calls} requested widths, verified divisor")

    if gp:
        # The close pair exercises the no-reference branch at a shorter cutoff.
        for p, q, narrow in [(131071, 524287, False),
                             (2147483647, 2305843009213693951, False),
                             (1000037, 1000039, True)]:
            n = p*q
            cutoff = isqrt(n)//n.bit_length() if narrow else 8*(isqrt(n)+1)
            def short_observation(k):
                assert k <= cutoff
                return odd_window_count(p, q, k)/(n-k) + rng.choice((-1,1))*0.001
            factor, calls, missing = recover_with_short_windows(n, short_observation, cutoff, gp)
            assert factor in (p, q) and missing == narrow
            print(f"PARI small roots at {n.bit_length()} bits: maximum allowed width "
                  f"{cutoff}, {calls} requested widths, no reference {missing}, verified divisor")


if __name__ == '__main__':
    main()
