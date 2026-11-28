"""Audit the modular packed-count decoder and its minimum robust modulus."""

from math import gcd
from pathlib import Path
from random import Random
import sys


PRIOR = Path(__file__).resolve().parents[1] / "polylog_factoring_2026_11_27"
sys.path.insert(0, str(PRIOR))

from check_single_quadratic_count import (  # noqa: E402
    direct_contrast,
    packed_count,
    stationary_correction,
)


def label_sets(n, modulus):
    radius = n // 4
    zero = {error % modulus for error in range(-radius, radius + 1)}
    stationary = {
        (sign * n + error) % modulus
        for sign in (-1, 1)
        for error in range(-radius, radius + 1)
    }
    return zero, stationary


def minimum_modulus(n):
    for modulus in range(2, 2 * n + 1):
        zero, stationary = label_sets(n, modulus)
        if zero.isdisjoint(stationary):
            return modulus
    raise AssertionError("2N must separate the labels")


def check_minimum_moduli():
    checked = overlaps = 0
    for n in range(5, 200, 2):
        expected = n + 2 * (n // 4) + 1
        assert minimum_modulus(n) == expected
        zero, stationary = label_sets(n, expected)
        assert zero.isdisjoint(stationary)
        for modulus in range(2, expected):
            zero, stationary = label_sets(n, modulus)
            assert zero & stationary
            overlaps += 1
        checked += 1
    return checked, overlaps


def check_packed_residues():
    rng = Random(281129)
    checks = 0
    for n in (15, 21, 45):
        for _ in range(3):
            scale = next(
                value
                for value in range(rng.randrange(1, n), n)
                if gcd(value, n) == 1
            )
            digit = rng.randrange(n)
            width = rng.randrange(1, min(4, n))
            offset = rng.randrange(n)
            alpha = next(
                value
                for value in range(rng.randrange(1, n), n)
                if gcd(value, n) == 1
            )
            beta = rng.randrange(n)
            args = n, scale, digit, width, offset, alpha, beta
            contrast = direct_contrast(*args)
            correction = stationary_correction(*args)
            baseline = width * n * n * ((n + 1) // 2)
            target = contrast - correction
            moduli = (2 * n, n + 2 * (n // 4) + 1)
            for polarity in (-1, 1):
                packed = packed_count(*args, polarity)
                assert packed == baseline + polarity * contrast
                for modulus in moduli:
                    kappa = packed % modulus
                    decoded = (polarity * (kappa - baseline) - correction) % modulus
                    assert decoded == target % modulus
                    checks += 1
    return checks


def check_mod_n_collision():
    for n in range(5, 200, 2):
        assert 0 % n == n % n
        zero, stationary = label_sets(n, n)
        assert 0 in zero & stationary


def main():
    moduli, overlaps = check_minimum_moduli()
    check_mod_n_collision()
    print(
        {
            "odd_moduli": moduli,
            "smaller_modulus_overlap_checks": overlaps,
            "explicit_packed_residue_checks": check_packed_residues(),
        }
    )


if __name__ == "__main__":
    main()
