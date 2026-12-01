"""Independent full-array checks for the centered Jacobi path and one displacement."""
from math import gcd, sqrt
from random import Random

import numpy as np


def jacobi(value, modulus):
    value %= modulus
    sign = 1
    while value:
        while value % 2 == 0:
            value //= 2
            if modulus % 8 in (3, 5):
                sign = -sign
        if value % 4 == modulus % 4 == 3:
            sign = -sign
        value, modulus = modulus % value, value
    return sign if modulus == 1 else 0


def centered_coordinates(n, gates, mobius=1):
    """Five coefficients of T s, plus its prediction on the three-dimensional block."""
    a = mobius / sqrt(n)
    b = sqrt(1 - a * a)
    unit, remainder, character = b, -a, 0j
    zero_value = 1
    odd = False
    for gate in gates:
        if isinstance(gate, int):
            phase = (1 if n % 4 == 1 else 1j) * jacobi(gate, n)
            unit, remainder = a * unit + b * remainder, b * unit - a * remainder
            character *= phase
            odd = not odd
        else:
            minus, zero, plus = gate
            mean, difference = (plus + minus) / 2, (plus - minus) / 2
            unit, character = mean * unit + difference * character, difference * unit + mean * character
            remainder *= zero
            zero_value *= zero

    # Basis order: uniform, delta at zero, unit mask, Jacobi, transformed unit mask.
    coefficients = np.array([0, 0, unit / b - a * remainder / b**2,
                             character / b, remainder / b**2], dtype=complex)
    coefficients[int(odd)] += zero_value
    unit_index, fourier_index = (4, 2) if odd else (2, 4)
    coefficients[unit_index] -= zero_value / b**2
    coefficients[fourier_index] += a * zero_value / b**2
    return coefficients, b * unit - a * remainder


def translation_matrix(n, shift, density):
    """Inner products between the five basis columns separated by a unit shift."""
    a = 1 / sqrt(n)
    pos, neg = jacobi(shift, n), jacobi(-shift, n)
    return np.array([
        [1, a, density, 0, 0],
        [a, 0, a, a * neg, a**2],
        [density, a, 2 * density - 1 + 2 / n, neg / n, a / n],
        [0, a * pos, pos / n, 1 / n, a * pos],
        [0, a**2, a / n, a * neg, 1 / n],
    ])


def direct_fourier(vector, h):
    n = len(vector)
    return (np.fft.ifft(vector, norm="ortho"))[(np.arange(n) * h) % n]


def direct_word(uniform, symbols, gates):
    vector = uniform.copy()
    for gate in gates:
        if isinstance(gate, int):
            vector = direct_fourier(vector, gate)
        else:
            vector = vector * np.array(gate)[symbols + 1]
    return vector


def random_word(rng, units, length):
    # Include unitary phases, projectors and strict contractions at the three symbols.
    values = (1, -1, 1j, -1j, 0, 0.5 + 0.5j)
    phases = values[:4] if rng.randrange(2) else values
    return [rng.choice(units) if rng.randrange(2) else tuple(rng.choice(phases) for _ in range(3))
            for _ in range(length)]


def check_close(left, right):
    np.testing.assert_allclose(left, right, rtol=0, atol=2e-11)


def weighted_permutation_estimate(n, lc, rc, image, inverse, weight, samples):
    """Public moment approximation. Supply uniform independent samples for Monte Carlo."""
    la, ld, lu, lv, lf = lc
    ra, rd, ru, rv, rf = rc
    a, h, b = la + lu, ld + lf, lv
    c, j, d = ra + ru, rd + rf, rv

    def summand(x):
        return (a + b * jacobi(x, n)).conjugate() * weight(x) * (c + d * jacobi(image(x), n))

    bulk = sum(summand(x) for x in samples) / len(samples)
    preimage = inverse(0)
    at_zero = h.conjugate() * weight(0) * (c + d * jacobi(image(0), n)) / sqrt(n)
    at_preimage = (a + b * jacobi(preimage, n)).conjugate() * weight(preimage) * j / sqrt(n)
    coincident = h.conjugate() * weight(0) * j if preimage == 0 else 0
    return bulk + at_zero + at_preimage + coincident


def prime_compression(prime):
    """Compute every off-axis local operator norm for this prime directly."""
    x = np.arange(prime)
    mask = (x != 0) / sqrt(prime - 1)
    chi = np.array([jacobi(int(k), prime) for k in x]) / sqrt(prime - 1)
    basis = np.column_stack((x == 0, mask, chi))
    largest = 0
    phase = np.exp(2j * np.pi * x / prime)
    for shift in range(1, prime):
        translated = np.roll(basis, shift, axis=0)
        for frequency in range(1, prime):
            shifted = phase[(frequency * x) % prime, None] * translated
            norm = np.linalg.norm(basis.T @ shifted, ord=2)
            largest = max(largest, norm)
    assert largest <= 9 / sqrt(prime) + 2e-11
    return (prime - 1)**2


def main():
    rng = Random(20261128)
    pairs = [(3, 5), (3, 7), (5, 11), (7, 11), (11, 13), (13, 17), (5, 101), (97, 103)]
    words, axes, transverse = 0, 0, 0
    for p, q in pairs:
        n = p * q
        x = np.arange(n)
        symbols = np.array([jacobi(k, n) for k in range(n)])
        units = [k for k in range(n) if gcd(k, n) == 1]
        uniform = np.full(n, 1 / sqrt(n))
        u = uniform * (symbols != 0)
        basis = np.column_stack((uniform, x == 0, u, uniform * symbols, direct_fourier(u, 1)))
        density = (p - 1) * (q - 1) / n
        defect = 1 - (p - 1) * (q - 1) / (n - 1)
        a = 1 / sqrt(n)
        eps = 1 if n % 4 == 1 else 1j

        def transform_coefficients(coefs, h):
            return coefs[[1, 0, 4, 3, 2]] * [1, 1, 1, jacobi(h, n) * eps, 1]

        for trial in range(28):
            gate_lists = [random_word(rng, units, trial), random_word(rng, units, 2 * trial)]
            if trial == 27:
                gate_lists = [[(1, -1, 1)], [(-1j, 1, 1j), 1] * 257]
            vectors, coordinates = [], []
            for gates in gate_lists:
                raw = direct_word(uniform, symbols, gates)
                coefs, prediction = centered_coordinates(n, gates)
                check_close(raw, basis @ coefs)
                assert np.sum(abs(coefs)) <= 6
                assert abs(np.vdot(uniform, raw) - prediction) <= 2 * defect + 2e-11
                check_close(np.vdot(uniform, raw), coefs @ [1, a, density, 0, 0])
                vectors.append(raw)
                coordinates.append(coefs)
                words += 1

            shift, frequency = rng.choice(units), rng.choice(units)
            left, right = vectors
            lc, rc = coordinates
            phases = np.exp(2j * np.pi * ((frequency * x) % n) / n)
            for offset, measured, lcol, rcol in [
                (shift, np.vdot(left, np.roll(right, shift)), lc, rc),
                (frequency, np.vdot(left, phases * right),
                 transform_coefficients(lc, -1), transform_coefficients(rc, -1)),
            ]:
                exact = np.vdot(lcol, translation_matrix(n, offset, density) @ rcol)
                check_close(measured, exact)
                public = np.vdot(lcol, translation_matrix(n, offset, 1) @ rcol)
                assert abs(measured - public) <= 72 * (1 - density) + 2e-11
                axes += 1
            assert abs(np.vdot(left, phases * np.roll(right, shift))) <= 81 / sqrt(n) + 2e-11
            transverse += 1

            # A nonlinear public permutation and a shifted mask. First average the
            # samples exactly to isolate the algebra from Monte Carlo error.
            if trial < 6:
                offset = trial

                def invert_units(k):
                    return pow(k, -1, n) if gcd(k, n) == 1 else k

                def image(k):
                    return (invert_units(k) + offset) % n

                def inverse(k):
                    return invert_units((k - offset) % n)

                def weight(k):
                    return (1, 1j, -1)[jacobi(k - shift, n) + 1]

                images = [image(k) for k in range(n)]
                weights = np.array([weight(k) for k in range(n)])
                measured = np.vdot(left, weights * right[images])
                public = weighted_permutation_estimate(n, lc, rc, image, inverse, weight, range(n))
                approximate_basis = basis[:, [0, 1, 0, 3, 1]]
                expected = np.vdot(approximate_basis @ lc, weights * (approximate_basis @ rc)[images])
                check_close(public, expected)
                error = 6 * sqrt(1 - density)
                assert abs(public - measured) <= 2 * error + error**2 + 2e-11

        # A one-mask path attains (1 - 1/N) times the centered error bound.
        _, prediction = centered_coordinates(n, [(1, -1, 1)])
        check_close(abs((2 * density - 1) - prediction), 2 * (1 - 1 / n) * defect)

    padded_words = 0
    for p, q, ell in [(3, 5, 17), (5, 7, 37), (7, 11, 79)]:
        n = p * q * ell
        uniform = np.full(n, 1 / sqrt(n))
        symbols = np.array([jacobi(k, n) for k in range(n)])
        u = uniform * (symbols != 0)
        basis = np.column_stack((uniform, np.arange(n) == 0, u, uniform * symbols, direct_fourier(u, 1)))
        defect = 1 - (p - 1) * (q - 1) * (ell - 1) / (n - 1)
        units = [k for k in range(n) if gcd(n, k) == 1]
        for trial in range(24):
            gates = random_word(rng, units, trial)
            coefs, prediction = centered_coordinates(n, gates, mobius=-1)
            raw = direct_word(uniform, symbols, gates)
            check_close(raw, basis @ coefs)
            assert abs(np.vdot(uniform, raw) - prediction) <= 2 * defect + 2e-11
            padded_words += 1

    local_checks = sum(prime_compression(r) for r in (3, 5, 7, 11, 13, 17, 31, 101))
    print(f"{len(pairs)} semiprimes, {words} centered words, {axes} axis amplitudes, "
          f"{transverse} transverse amplitudes, {6 * len(pairs)} weighted permutations, "
          f"{padded_words} padded words, {local_checks} local compressions")


if __name__ == "__main__":
    main()
