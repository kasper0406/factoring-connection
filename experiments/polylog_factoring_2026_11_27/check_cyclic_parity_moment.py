"""Direct checks, a public baseline, and recovery from a constant-accuracy moment."""
from math import cos, gcd, pi, sin
from random import Random

from check_cyclotomic_interval_density import locate_frequency

import mpmath as mp
import numpy as np
from sympy import Poly, cyclotomic_poly, isprime, nextprime, symbols


def geometric_moments(z, length):
    """Return the sums of z^j, j*z^j and j^2*z^j for 0 <= j < length."""
    power = 1
    s0 = s1 = s2 = 0
    width = 0
    for bit in bin(length)[2:]:
        # Concatenate the current block with a translated copy.
        s2 += power * (s2 + 2 * width * s1 + width**2 * s0)
        s1 += power * (s1 + width * s0)
        s0 += power * s0
        power *= power
        width *= 2
        if bit == '1':
            s0 += power
            s1 += width * power
            s2 += width**2 * power
            power *= z
            width += 1
    return s0, s1, s2


def public_baseline(n, lag):
    """First modulated moment of the two public sawtooths b(x) = 2[x]/n - 1."""
    h = lag % n
    cuts = sorted({0, h, n - h, n})
    with mp.workprec(7*n.bit_length() + 60):
        z = mp.expjpi(-mp.mpf(2)/n)
        total = 0
        for start, stop in zip(cuts, cuts[1:]):
            c1 = 2*((start-h) % n) - n
            c2 = 2*((start+h) % n) - n
            s0, s1, s2 = geometric_moments(z, stop-start)
            total += z**start * (4*s2 + 2*(c1+c2)*s1 + c1*c2*s0)
        return complex(total / n**3)


def recover_from_cosines(n, observe):
    estimate, calls = locate_frequency(n, observe, 1 << n.bit_length())
    root = round(estimate) % n
    divisor = gcd(root-1, n)
    assert 1 < divisor < n and root**2 % n == 1
    return divisor, calls


def coefficients(p, q):
    """Factor-supplied labels built by enumerating the two-generator semigroup."""
    n = p*q
    member = np.zeros(n, dtype=np.int8)
    for start in range(0, n, p):
        member[start::q] = 1
    coeff = member - np.roll(member, 1)
    coeff[0] += 1
    return member, coeff


def fft_moment(signal):
    n = len(signal)
    j = np.arange(n)
    transform = np.fft.fft(signal)/n
    output = np.empty(n, complex)
    output[(2*j-1) % n] = transform * transform[(1-j) % n]
    return n*np.fft.ifft(output)


def prime_for_scale(n, d, rng):
    target = 4*pow(d, -1, n) % n
    low = n**3
    first = low + (target-low) % n
    count = (2*low-first)//n + 1
    while True:
        ell = first + n*rng.randrange(count)
        if isprime(ell):
            return ell


def check_chosen_pads(p, q, centered_bits, rng):
    n = p*q
    u = (2*p*pow(p, -1, q)-1) % n
    for _ in range(20):
        d = rng.randrange(1, n)
        while gcd(d, n) != 1:
            d = rng.randrange(1, n)
        ell = prime_for_scale(n, d, rng)
        m = n * ell
        roots = [(s+n*((t-s)*pow(n, -1, ell) % ell)) % m
                 for s in (1, n-1, u, n-u) for t in (-1, 1)]
        even = 1 - sum(1 < x <= m//4 for x in roots) % 2
        orientation = even if 2*d < n else 1-even
        assert orientation == centered_bits[d]


def check_full_grid(p, q, rng, literal):
    n = p*q
    h = np.arange(n, dtype=np.int64)
    e = p * pow(p, -1, q)
    u = (2*e-1) % n
    member, coeff = coefficients(p, q)
    offset = (p+q)//2
    centered = np.zeros(n, dtype=np.int8)
    centered[offset:] = member[:n-offset]
    public = h/n
    raw_residual = member-public
    centered_residual = centered-public
    cosine = np.cos(2*pi*((u*h) % n)/n)
    kappa = 1/(2*n*sin(pi/p)*sin(pi/q))
    uncentered_gain = -kappa*np.exp(1j*pi*(1/p+1/q))
    centered_moment = fft_moment(centered_residual)
    uncentered_moment = fft_moment(raw_residual)
    np.testing.assert_allclose(centered_moment, -kappa*cosine, atol=1e-12, rtol=0)
    np.testing.assert_allclose(uncentered_moment, uncentered_gain*cosine, atol=1e-12, rtol=0)

    baseline = fft_moment(2*public-1)
    moment = fft_moment(2*member-1)-baseline
    assert np.max(abs(moment-4*uncentered_moment)) <= 12/p
    for k in (0, 1, n//2, rng.randrange(n)):
        assert abs(baseline[k]-public_baseline(n, k)) < 1e-11
    if literal:
        x = symbols('x')
        cyclo = Poly(cyclotomic_poly(n, x), x)
        assert np.array_equal(coeff, [int(cyclo.nth(k)) for k in range(n)])
        support_prefix = np.cumsum(np.abs(coeff))
        weight = np.exp(-2j*pi*h/n)
        for lag in range(n):
            left, right = (h-lag) % n, (h+lag) % n
            wraps = (right < left).astype(np.int8)
            count = support_prefix[right]-support_prefix[left]+wraps*support_prefix[-1]
            pair = (count+wraps) % 2
            assert np.array_equal(pair, member[left] ^ member[right])
            literal_value = np.mean(weight*(1-2*pair))-baseline[lag]
            assert abs(literal_value-moment[lag]) < 1e-12
            signed_reading = np.mean(weight*(member[right]-member[left]))
            public_signed = (np.exp(2j*pi*lag/n)-np.exp(-2j*pi*lag/n))*np.mean(weight*public)
            assert abs(signed_reading-public_signed) < 1e-12
        check_chosen_pads(p, q, centered, rng)
    return moment, u


def main():
    rng = Random(2026112802)
    pairs = [(3, 5), (5, 7), (7, 13), (11, 13), (13, 17), (31, 37), (101, 107), (1009, 1013)]
    checked_lags = checked_windows = 0
    for p, q in pairs:
        literal = p*q < 250
        moment, root = check_full_grid(p, q, rng, literal)
        checked_lags += p*q
        if literal:
            checked_windows += (p*q)**2
        if p >= 101:
            n = p*q
            def observe(lag):
                numerator = moment[lag] + rng.choice((-1, 1))*0.001
                return (numerator/moment[0]).real
            error = max(abs((moment[k]/moment[0]).real-cos(2*pi*((root*k)%n)/n))
                        for k in range(n))
            assert error + 0.001/abs(moment[0]) < 0.02
            factor, calls = recover_from_cosines(n, observe)
            print(f"full pair-moment table {n}: factor {factor}, {calls} distinct lags, "
                  f"max noiseless cosine error {error:.7f}")
    print(f"{checked_lags} lags in each residual convention, {checked_windows} literal windows, 100 chosen prime pads")
    for bits in (64, 128, 256):
        p = int(nextprime((1 << (bits//2-1)) + rng.getrandbits(bits//2-2)))
        q = int(nextprime((1 << (bits//2-1)) + rng.getrandbits(bits//2-2)))
        n = p*q
        root = (2*p*pow(p, -1, q)-1) % n
        gain = -1/(2*n*sin(pi/p)*sin(pi/q))
        def noisy_moment(h):
            # The factors supply only the synthetic high-bit reference reading.
            return gain*cos(2*pi*((root*h) % n)/n) + rng.choice((-1, 1))*0.0002
        reference = noisy_moment(0)
        factor, calls = recover_from_cosines(n, lambda h: noisy_moment(h)/reference)
        assert factor in (p, q)
        print(f"synthetic centered moment {n.bit_length()} bits: verified divisor in {calls} distinct lags")


if __name__ == "__main__":
    main()
