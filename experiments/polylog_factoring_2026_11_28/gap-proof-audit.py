"""Adversarial controls for the one-sided quadratic-gap reduction."""

from math import gcd, prod
from pathlib import Path
from random import Random
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from experiments.polylog_factoring_2026_11_27.check_single_quadratic_count import (
    direct_contrast,
    packed_count,
    stationary_correction,
)
from experiments.polylog_factoring_2026_11_27.check_square_digit_isolation import (
    input_blocks,
)


def roots_of_one(modulus):
    return [value for value in range(modulus) if value * value % modulus == 1]


def find_good_trial(components, rng):
    modulus = prod(components)
    mixed = [root for root in roots_of_one(modulus) if root not in (1, modulus - 1)]
    # A wider-than-asymptotic window deliberately keeps nonstationary blocks
    # so the finite control exercises comparator transitions.
    width = max(2, modulus // (2 * (len(mixed) + 2)))

    for trial in range(1, 20_001):
        scale = rng.randrange(1, modulus)
        offset = rng.randrange(modulus)
        if gcd(scale, modulus) != 1:
            continue
        selected = [
            root
            for root in mixed
            if (scale * root + offset) % modulus < width
        ]
        if len(selected) != 1:
            continue

        alpha = next(
            value
            for value in range(rng.randrange(1, modulus), modulus)
            if gcd(value, modulus) == 1
        )
        beta = rng.randrange(modulus)
        digits = np.arange(modulus, dtype=np.int64)
        residual = np.zeros(modulus, dtype=np.int64)
        stationary = np.zeros(modulus, dtype=np.int64)
        half = (modulus - 1) // 2

        for lower, _, upper, slope, divisor in input_blocks(modulus, scale):
            if (
                divisor == 1
                or lower in (scale, modulus - scale)
                or (lower + offset) % modulus >= width
            ):
                continue
            sign = 1 if (alpha * lower + beta) % modulus <= half else -1
            count = (half - (upper + slope * digits) % divisor) // divisor
            change = sign * divisor * (count - count[0])
            if divisor == modulus:
                stationary += change
            else:
                residual += change

        nonzero = stationary[stationary != 0]
        if not len(nonzero):
            continue
        assert set(abs(nonzero)) == {modulus}
        assert len(set(int(value > 0) for value in nonzero)) == 1
        polarity = 1 if nonzero[0] > 0 else -1
        true_bit = stationary != 0
        centered = polarity * (stationary + residual)

        # Use the worst answer for the planted bit whenever the promise permits it.
        answer = np.empty(modulus, dtype=np.int8)
        for digit, value in enumerate(centered):
            if 4 * value <= modulus:
                answer[digit] = 0
            elif 4 * value >= 3 * modulus:
                answer[digit] = 1
            else:
                answer[digit] = 1 - int(true_bit[digit])

        mismatch = answer != true_bit
        residual_bad = 4 * np.abs(residual) > modulus
        in_gap = (4 * centered > modulus) & (4 * centered < 3 * modulus)
        assert np.all(~mismatch | residual_bad)
        bad_fraction = float(np.mean(residual_bad))
        coefficient = abs(np.fft.fft(answer)[2 * selected[0] % modulus] / modulus)
        divisor = gcd(2 * selected[0] - 2, modulus)
        if bad_fraction <= 0.125 and coefficient >= 0.15:
            assert 1 < divisor < modulus
            return {
                "N": modulus,
                "roots": len(mixed) + 2,
                "width": width,
                "trial": trial,
                "residual_nonzero_fraction": round(float(np.mean(residual != 0)), 6),
                "bad_fraction": round(bad_fraction, 6),
                "gap_fraction": round(float(np.mean(in_gap)), 6),
                "mismatch_fraction": round(float(np.mean(mismatch)), 6),
                "coefficient": round(float(coefficient), 6),
                "divisor": divisor,
            }
    raise AssertionError(f"no controlled singleton trial for {modulus}")


def check_packed_three_prime_counts(rng):
    modulus = 105
    checked = 0
    for _ in range(4):
        scale = next(
            value
            for value in range(rng.randrange(1, modulus), modulus)
            if gcd(value, modulus) == 1
        )
        digit = rng.randrange(modulus)
        offset = rng.randrange(modulus)
        alpha = next(
            value
            for value in range(rng.randrange(1, modulus), modulus)
            if gcd(value, modulus) == 1
        )
        beta = rng.randrange(modulus)
        width = 1
        args = modulus, scale, digit, width, offset, alpha, beta
        contrast = direct_contrast(*args)
        correction = stationary_correction(*args)
        baseline = width * modulus * modulus * ((modulus + 1) // 2)
        for polarity in (-1, 1):
            packed = packed_count(*args, polarity)
            assert packed == baseline + polarity * contrast
            centered = packed - baseline - polarity * correction
            assert centered == polarity * (contrast - correction)
            checked += 1
    return checked


def check_nonunit_shortcut():
    results = []
    for modulus, alpha in ((105, 15), (315, 21), (1155, 33)):
        divisor = gcd(alpha, modulus)
        assert 1 < divisor < modulus
        results.append((modulus, alpha, divisor))
    return results


def main():
    rng = Random(281128)
    packed = check_packed_three_prime_counts(rng)
    trials = [
        find_good_trial(components, rng)
        for components in ((3, 5, 7), (9, 5, 7), (3, 5, 7, 11))
    ]
    print(
        {
            "packed_three_prime_counts": packed,
            "adversarial_gap_trials": trials,
            "nonunit_gcd_shortcuts": check_nonunit_shortcut(),
        }
    )


if __name__ == "__main__":
    main()
