"""Verify the rational-cut readouts, collisions, CRT, and public score controls."""

import argparse
import sys
from collections import Counter
from math import gcd, isqrt, log2, prod
from pathlib import Path
from random import Random

import numpy as np
from sympy import (
    factorint,
    isprime,
    jacobi_symbol,
    nextprime,
    primerange,
    primitive_root,
)

from rational_square_buckets import (
    bucket_support,
    compile_anchor,
    compile_prime,
    factor_all_rational,
    reconstruct,
    selected_factors_from_lists,
    selected_factors_short,
)

sys.path.insert(
    0, str(Path(__file__).resolve().parents[1] / "polylog_factoring_2026_11_28")
)
from check_half_square_prefix import scan_table


def powers_selected(factors, c):
    return [
        p**s for p, e in factors if jacobi_symbol(c, p) < 0 for s in range(1, e + 1)
    ]


def true_support(powers, ell):
    counts = Counter(pow(u, 2, ell) for u in powers)
    return tuple(sorted(z for z, hits in counts.items() if hits % 2))


def literal_blocks():
    rng = Random(743)
    total = 0
    for n in range(3, 302, 2):
        factors = tuple(factorint(n).items())
        for c in {2, n - 1, rng.randrange(1, n)}:
            if gcd(c, n) > 1:
                continue
            raw, scaled = scan_table(n), scan_table(n, c)

            def oracle(m, k, a, d):
                assert (m, k) == (n, c)
                return raw[n * a // d] ^ scaled[n * a // d]

            powers = powers_selected(factors, c)
            for ell in (3, 7, 11, 19, 23, 31, 43):
                if n % ell:
                    assert bucket_support(
                        n, c, compile_prime(ell), oracle
                    ) == true_support(powers, ell)
                    total += 1
    print("literal bucket comparisons", total, flush=True)


def certificate_checks():
    rng = Random(12411)
    nontrivial = []
    for ell in primerange(3, 360):
        if ell % 4 != 3:
            continue
        plan = compile_prime(ell)
        if plan.anchor > 1:
            nontrivial.append((ell, plan.anchor))
        n = 5 * 13
        for _ in range(5):
            powers = [rng.randrange(1, 10000, 2) for _ in range(rng.randrange(2, 20))]
            powers = [u for u in powers if u % ell]

            def oracle(m, c, a, d):
                return sum(a * u // d for u in powers) % 2

            # Arbitrary unit histograms need only their total parity as public input.
            assert bucket_support(
                n, 1, plan, oracle, (-1) ** len(powers)
            ) == true_support(powers, ell)
    for ell in (3, 7, 11, 19):
        anchor = 1 << (2 * ell).bit_length()
        assert compile_anchor(ell, anchor) is not None
    print("auxiliary primes through 359 requiring a shift", nontrivial, flush=True)


def exact_small():
    examples = []
    for n, c in (
        (9, 2),
        (15, 2),
        (15, 7),
        (21, 5),
        (27, 2),
        (35, 2),
        (45, 7),
        (45, 11),
        (45, 19),
        (105, 11),
    ):
        raw, scaled = scan_table(n), scan_table(n, c)
        calls = 0

        def oracle(m, k, a, d):
            nonlocal calls
            calls += 1
            return scaled[m * a // d] ^ raw[m * a // d]

        result = reconstruct(n, c, oracle)
        expected = prod(
            p**e for p, e in factorint(n).items() if jacobi_symbol(c, p) < 0
        )
        assert result == expected
        examples.append((n, c, result, calls))
    print(
        "certified full-bound reconstructions with literal parity", examples, flush=True
    )


def class_number_certificates():
    from flint import fmpz_poly
    from sympy import n_order

    even = []
    checked = 0
    for ell in primerange(7, 360):
        if ell % 4 != 3:
            continue
        h = (ell - 1) // 2
        generator = int(primitive_root(ell))
        halves = [pow(generator, 2 * j, ell) for j in range(h)]
        window = fmpz_poly([int(2 * x > ell) for x in halves])
        determinant = abs(int(fmpz_poly([1] * h).resultant(window)))
        odd_polynomial = fmpz_poly([2 * pow(generator, j, ell) - ell for j in range(h)])
        odd_product = abs(
            int(fmpz_poly([1] + [0] * (h - 1) + [1]).resultant(odd_polynomial))
        )
        divisor = (2 * ell) ** (h - 1)
        assert odd_product % divisor == 0
        relative = odd_product // divisor
        quadratic = -sum(j * int(jacobi_symbol(j, ell)) for j in range(1, ell)) // ell
        eta = int(jacobi_symbol(2, ell))
        order = int(n_order((eta * 2) % ell, ell))
        correction = (2**order - eta) ** (h // order) // (2 - eta)
        assert relative * correction == ell * quadratic * determinant
        assert (relative % 2 == 1) == (compile_prime(ell).anchor == 1)
        if relative % 2 == 0:
            even.append((ell, (relative & -relative).bit_length() - 1))
        checked += 1
    print(
        "independent class-number products",
        checked,
        "even cases and valuations",
        even,
        flush=True,
    )


def native_examples():
    for n in (101**2 * 103, 101 * 103 * 107, 500131, 8697541, 15030229):
        c = 2
        raw, scaled = scan_table(n), scan_table(n, c)
        calls = 0
        moduli = set()

        def oracle(m, k, a, d):
            nonlocal calls
            calls += 1
            moduli.add(d)
            return scaled[n * a // d] ^ raw[n * a // d]

        result = reconstruct(n, c, oracle, early_split=True)
        assert 1 < result < n and n % result == 0
        print(
            "input-only tables",
            n,
            "scale",
            c,
            "factor",
            result,
            "calls",
            calls,
            "largest denominator",
            max(moduli, default=1),
            flush=True,
        )


def factored_examples():
    # All parity readings in this diagnostic explicitly use the supplied factors.
    def next_in_class(start, residue, modulus):
        value = start + (residue - start) % modulus
        while not isprime(value):
            value += modulus
        return value

    rng = Random(9391)
    collision_primes = [
        next_in_class(10000 + 3000 * j, 1, 4 * 3 * 7 * 11) for j in range(5)
    ]
    examples = [
        [(p, 1) for p in collision_primes],
        [(101, 4), (103, 3), (109, 2)],
        [(101, 1), (103, 1), (107, 1), (109, 1), (113, 1), (127, 1)],
    ]
    for bits in (64, 128, 256, 512, 1024):
        p = int(nextprime((1 << (bits // 2 - 1)) + rng.getrandbits(bits // 2 - 3)))
        q = int(nextprime((1 << (bits // 2 - 1)) + rng.getrandbits(bits // 2 - 3)))
        examples.append([(p, 1), (q, 1)])
    from flint import fmpz

    for fs in examples:
        assert all(fmpz(p).is_prime() for p, e in fs)
        n = prod(p**e for p, e in fs)
        c = 2
        while gcd(c, n) != 1 or len({int(jacobi_symbol(c, p)) for p, e in fs}) != 2:
            c += 1
        powers = powers_selected(fs, c)
        calls = 0
        denominators = set()

        def reference(m, k, a, d):
            nonlocal calls
            calls += 1
            denominators.add(d)
            return sum(a * u // d for u in powers) % 2

        result = reconstruct(n, c, reference, early_split=True)
        assert 1 < result < n and n % result == 0
        print(
            "factored reference",
            n.bit_length(),
            "bits",
            "number of primes",
            len(fs),
            "factor bits",
            result.bit_length(),
            "calls",
            calls,
            "largest denominator",
            max(denominators, default=1),
            flush=True,
        )


def lattice_checks():
    # Meet the proof's full budget even in this small test.
    for n, c in ((15, 7), (45, 11)):
        raw, scaled = scan_table(n), scan_table(n, c)

        def oracle(m, k, a, d):
            return raw[n * a // d] ^ scaled[n * a // d]

        expected = 5 if n == 15 else 9
        expected_factors = dict(factorint(expected))
        assert selected_factors_short(n, c, oracle) == expected_factors
        blocks = []
        modulus = 1
        damaged = 1
        ell = 2
        while modulus.bit_length() <= 32 * n.bit_length() ** 2:
            ell = int(nextprime(ell))
            if ell % 4 != 3 or n % ell == 0:
                continue
            support = bucket_support(n, c, compile_prime(ell), oracle)
            modulus *= ell
            if (damaged * ell) ** 4 <= modulus:
                support = (0,)
                damaged *= ell
            blocks.append((ell, support))
        assert selected_factors_from_lists(n, c, blocks) == expected_factors
        assert damaged**4 <= modulus
        print(
            "lattice clean and corrupt",
            "n",
            n,
            "divisor",
            expected,
            "blocks",
            len(blocks),
            "log weight damaged",
            round(log2(damaged) / log2(modulus), 5),
            flush=True,
        )


def one_modulus_complete():
    for n in (1, 7, 8, 9, 15, 18, 30, 45):
        calls = 0
        masks = {}

        def oracle(odd, c, a, d):
            nonlocal calls
            calls += 1
            assert odd == n // (n & -n)
            if c not in masks:
                masks[c] = scan_table(odd, c)
            return masks[c][odd * a // d] ^ scan_table(odd)[odd * a // d]

        factors = factor_all_rational(n, oracle, Random(777 + n))
        assert factors == factorint(n)
        print("one-modulus complete", n, factors, "calls", calls, flush=True)


def score_trials():
    rng = Random(557290)
    scores = []
    minimax = []
    for ell in primerange(11, 100):
        g = int(primitive_root(ell))
        residues = [pow(g, j, ell) for j in range(ell - 1)]
        odd = [r if r % 2 else r + ell for r in residues]
        waves = 1 - 2 * ((np.outer(odd, odd) // ell) % 2)
        coefficients = np.fft.fft(waves[0]) / (ell - 1)
        order = int(np.argmax(abs(coefficients)))
        character = np.exp(2j * np.pi * order * np.arange(ell - 1) / (ell - 1))
        peaks = abs(waves @ character / (ell - 1))
        assert np.max(peaks) - np.min(peaks) < 1e-12
        assert np.min(peaks) >= 1 / np.sqrt((ell - 1) / 2) - 1e-12
        minimax.append(float(np.min(peaks) * np.sqrt((ell - 1) / 2)))
        scores.append((ell, odd, residues, waves))
    for bits in (32, 64, 128):
        observations = []
        for _ in range(16):

            def sample(residue):
                value = (1 << (bits // 2 - 1)) + rng.getrandbits(bits // 2 - 2)
                value += (residue - value) % 4
                while not isprime(value):
                    value += 4
                return value

            p, q = sample(3), sample(1)
            n = p * q
            for ell, odd, residues, waves in scores:
                signs = [int(jacobi_symbol(isqrt(a * n // (2 * ell)), n)) for a in odd]
                correlations = abs(waves @ signs)
                total = float(np.linalg.norm(correlations))
                if total:
                    observations.append(
                        float(
                            correlations[residues.index(p % ell)]
                            * np.sqrt(ell - 1)
                            / total
                        )
                    )
                else:
                    observations.append(0.0)
        print(
            "native boundary-score normalized squared weight",
            bits,
            "bits",
            len(observations),
            "blocks",
            round(float(np.mean(np.square(observations))), 5),
            flush=True,
        )
    print(
        "minimax character amplitude times sqrt(half the group size)",
        min(minimax),
        max(minimax),
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scale", action="store_true")
    parser.add_argument("--native", action="store_true")
    args = parser.parse_args()
    literal_blocks()
    certificate_checks()
    class_number_certificates()
    exact_small()
    score_trials()
    if args.native:
        native_examples()
        lattice_checks()
        one_modulus_complete()
    if args.scale:
        factored_examples()
