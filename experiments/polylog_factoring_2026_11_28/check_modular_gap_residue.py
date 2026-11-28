"""Check that a packed count modulo 2N supplies the gap decoder bit."""

from math import gcd, prod
from random import Random

import numpy as np

from pathlib import Path
import sys


PRIOR = Path(__file__).resolve().parents[1] / "polylog_factoring_2026_11_27"
sys.path.insert(0, str(PRIOR))

from check_single_quadratic_count import (  # noqa: E402
    direct_contrast,
    packed_count,
    stationary_correction,
)
from check_square_digit_isolation import input_blocks  # noqa: E402


def roots_of_unity(n):
    return [value for value in range(n) if value * value % n == 1]


def hidden_stationary(n, c, j, width, offset, alpha, beta):
    """Contribution from mixed stationary blocks, using roots as a control."""
    modulus = n * n
    half = (n - 1) // 2
    total = 0
    frequencies = []
    for root in roots_of_unity(n):
        if root in (1, n - 1):
            continue
        lower = c * root % n
        if (lower + offset) % n >= width:
            continue
        sign = 1 if (alpha * lower + beta) % n <= half else -1
        phase0 = 2 * root * c % modulus
        phase1 = 2 * root * (c + n * j) % modulus
        total += n * sign * ((phase1 // n <= half) - (phase0 // n <= half))
        frequencies.append(2 * root % n)
    return total, frequencies


def residue_bit(delta, n):
    """Decode the two disjoint radius-N/4 arcs in Z/(2N)."""
    residue = delta % (2 * n)
    distance_zero = min(residue, 2 * n - residue)
    distance_n = abs(residue - n)
    if 4 * distance_zero <= n:
        return 0
    if 4 * distance_n <= n:
        return 1
    return None


def singleton_parameters(n, rng):
    mixed = [root for root in roots_of_unity(n) if root not in (1, n - 1)]
    for width in range(1, n + 1):
        for _ in range(2000):
            c = rng.randrange(1, n)
            if gcd(c, n) != 1:
                continue
            offset = rng.randrange(n)
            selected = [
                root for root in mixed if (c * root + offset) % n < width
            ]
            if len(selected) == 1:
                return c, width, offset, selected[0]
    raise AssertionError("no singleton window found")


def check_case(n, rng):
    c, width, offset, isolated = singleton_parameters(n, rng)
    alpha = next(value for value in range(1, n) if gcd(value, n) == 1)
    beta = rng.randrange(n)
    baseline = width * n * n * ((n + 1) // 2)
    good = errors = 0
    for j in range(n):
        args = (n, c, j, width, offset, alpha, beta)
        contrast = direct_contrast(*args)
        correction = stationary_correction(*args)
        hidden, frequencies = hidden_stationary(*args)
        assert frequencies == [2 * isolated % n]
        residual = contrast - correction - hidden
        if 4 * abs(residual) > n:
            continue
        good += 1
        truth = int(hidden != 0)
        # The identity K_sigma=B+sigma*D_raw lets us check every digit
        # cheaply. Fresh explicit packed counts below check the encoding.
        for polarity in (-1, 1):
            kappa = (baseline + polarity * contrast) % (2 * n)
            delta = (polarity * (kappa - baseline) - correction) % (2 * n)
            got = residue_bit(delta, n)
            errors += got != truth
            assert got == truth
    assert good > 0
    divisor = gcd(2 * isolated - 2, n)
    assert 1 < divisor < n

    # Charge the actual ten-coordinate point count on two digits and both
    # polarities instead of relying only on the proved packing identity.
    explicit = 0
    for j in (0, n // 3):
        args = (n, c, j, width, offset, alpha, beta)
        contrast = direct_contrast(*args)
        for polarity in (-1, 1):
            packed = packed_count(*args, polarity)
            assert packed == baseline + polarity * contrast
            explicit += 1
    return {
        "N": n,
        "width": width,
        "good_digits": good,
        "explicit_packed_counts": explicit,
        "divisor": divisor,
        "errors": errors,
    }


def spectral_case(components, rng):
    """Check the residue classifier on the prior full-spectrum controls."""
    n = prod(components)
    mixed = [root for root in roots_of_unity(n) if root not in (1, n - 1)]
    width = max(1, n // (8 * (len(mixed) + 2)))
    while True:
        c, offset = rng.randrange(1, n), rng.randrange(n)
        if gcd(c, n) != 1:
            continue
        selected = [
            root for root in mixed if (c * root + offset) % n < width
        ]
        if len(selected) == 1:
            isolated = selected[0]
            break
    alpha, beta = rng.randrange(n), rng.randrange(n)
    digits = np.arange(n, dtype=np.int64)
    residual = np.zeros(n, dtype=np.int64)
    hidden = np.zeros(n, dtype=np.int64)
    half = (n - 1) // 2
    for x, _, upper, slope, divisor in input_blocks(n, c):
        if divisor == 1 or x in (c, n - c) or (x + offset) % n >= width:
            continue
        sign = 1 if (alpha * x + beta) % n <= half else -1
        count = (half - (upper + slope * digits) % divisor) // divisor
        change = sign * divisor * (count - count[0])
        if divisor == n:
            hidden += change
        else:
            residual += change
    truth = abs(hidden) > 0
    decoded = np.array(
        [residue_bit(int(value), n) for value in hidden + residual],
        dtype=object,
    )
    proof_good = 4 * np.abs(residual) <= n
    errors = np.array(
        [False if value is None else value != expected for value, expected in zip(decoded, truth, strict=True)]
    )
    assert all(decoded[index] is not None for index in np.flatnonzero(proof_good))
    assert not np.any(errors & proof_good)
    completed = np.array(
        [rng.getrandbits(1) if value is None else value for value in decoded],
        dtype=np.int64,
    )
    coefficient = abs(np.fft.fft(completed)[2 * isolated % n] / n)
    divisor = gcd(2 * isolated - 2, n)
    assert coefficient > 0.2 and 1 < divisor < n
    return {
        "N": n,
        "width": width,
        "proof_good_fraction": round(float(np.mean(proof_good)), 6),
        "coefficient": round(float(coefficient), 6),
        "divisor": divisor,
    }


def check():
    rng = Random(281128)
    cases = [15, 21, 45]
    results = [check_case(n, rng) for n in cases]
    spectra = [
        spectral_case(components, rng)
        for components in ((3, 5), (9, 25), (9, 5, 49), (101, 109))
    ]
    print({"encoding": results, "spectral": spectra})


if __name__ == "__main__":
    check()
