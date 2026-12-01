"""Finite Fourier completion controls for clipped modular hyperbolas.

The low-pass interval masks give exactly the corresponding truncated
Kloosterman completion.  The program measures the worst absolute count error
over translated half-interval boxes at square moduli M=N^2.
"""

from math import gcd

import numpy as np


def interval_mask(modulus: int, start: int, length: int) -> np.ndarray:
    mask = np.zeros(modulus, dtype=float)
    mask[(start + np.arange(length)) % modulus] = 1.0
    return mask


def low_pass(mask: np.ndarray, cutoff: int) -> np.ndarray:
    """Keep additive frequencies whose symmetric representative is <= cutoff."""
    modulus = len(mask)
    spectrum = np.fft.fft(mask)
    frequencies = np.minimum(np.arange(modulus), modulus - np.arange(modulus))
    spectrum[frequencies > cutoff] = 0
    return np.fft.ifft(spectrum).real


def inverse_graph(modulus: int, scale: int) -> tuple[np.ndarray, np.ndarray]:
    xs = np.array([x for x in range(modulus) if gcd(x, modulus) == 1])
    ys = np.array([(scale * pow(int(x), -1, modulus)) % modulus for x in xs])
    return xs, ys


def worst_box_error(
    modulus: int,
    scale: int,
    cutoff: int,
    starts: range,
) -> tuple[float, tuple[int, int], float]:
    """Return worst error and witness for half-by-half cyclic boxes."""
    length = (modulus - 1) // 2
    xs, ys = inverse_graph(modulus, scale)
    exact_masks = [interval_mask(modulus, start, length) for start in starts]
    smooth_masks = [low_pass(mask, cutoff) for mask in exact_masks]
    exact_left = np.stack([mask[xs] for mask in exact_masks])
    exact_right = np.stack([mask[ys] for mask in exact_masks])
    smooth_left = np.stack([mask[xs] for mask in smooth_masks])
    smooth_right = np.stack([mask[ys] for mask in smooth_masks])
    exact_counts = exact_left @ exact_right.T
    approximations = smooth_left @ smooth_right.T
    errors = np.abs(exact_counts - approximations)
    flat_index = int(np.argmax(errors))
    left_index, right_index = np.unravel_index(flat_index, errors.shape)
    return (
        float(errors[left_index, right_index]),
        (starts[left_index], starts[right_index]),
        float(exact_counts[left_index, right_index]),
    )


def check_exact_completion() -> None:
    """Full additive spectrum must reproduce every tested box count."""
    for modulus in (45, 49, 75, 121):
        starts = range(0, modulus, max(1, modulus // 11))
        error, _, _ = worst_box_error(
            modulus, 1, modulus // 2, starts
        )
        assert error < 1e-8


def experiment() -> list[dict[str, object]]:
    check_exact_completion()
    rows = []
    for integer in (9, 15, 21, 25, 35):
        modulus = integer * integer
        # A deterministic grid covers every start for the first three controls
        # and 71 evenly spaced starts for the larger two.
        step = 1 if modulus <= 625 else max(1, modulus // 71)
        starts = range(0, modulus, step)
        cutoffs = []
        cutoff = 1
        while cutoff < modulus // 2:
            cutoffs.append(cutoff)
            cutoff *= 2
        cutoffs.append(modulus // 2)
        measurements = []
        first_target = None
        for cutoff in cutoffs:
            error, witness, exact = worst_box_error(modulus, 1, cutoff, starts)
            measurements.append((cutoff, round(error, 6)))
            if first_target is None and error < integer / 2:
                first_target = cutoff
                target_witness = witness
                target_exact = exact
        rows.append(
            {
                "N": integer,
                "M": modulus,
                "starts": len(starts),
                "first_cutoff_below_N_over_2": first_target,
                "fraction_of_full_spectrum": (
                    None if first_target is None else round(2 * first_target / modulus, 4)
                ),
                "witness_at_first_cutoff": (
                    None if first_target is None else target_witness
                ),
                "exact_count_at_witness": (
                    None if first_target is None else target_exact
                ),
                "errors": measurements,
            }
        )
    return rows


if __name__ == "__main__":
    for row in experiment():
        print(row)
