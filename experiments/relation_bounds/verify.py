"""Reproduce the baseline and the follow-up research checks."""
from difflib import unified_diff
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CASES = (
    ("check_relations.py", "checks.txt"),
    ("tracks/sieve/check_progressions.py", "checks.txt"),
    ("tracks/curves/check_conic.py", "checks.txt"),
    ("tracks/tensor/check_frontier.py", "checks.txt"),
    ("tracks/curves/check_sign_partition.py", "sign-checks.txt"),
    ("tracks/sieve/check_masks.py", "mask-checks.txt"),
    ("tracks/sieve/check_moments.py", "moment-checks.txt"),
    ("tracks/curves/check_cycles.py", "cycle-checks.txt"),
    ("tracks/tensor/check_corner.py", "corner-checks.txt"),
    ("tracks/tensor/check_interior.py", "interior-checks.txt"),
    ("tracks/sieve/check_windows.py", "window-checks.txt"),
    ("tracks/curves/check_shifted.py", "shifted-checks.txt"),
    ("tracks/curves/check_five.py", "five-checks.txt"),
    ("tracks/curves/check_finite_tests.py", "finite-test-checks.txt"),
    ("tracks/curves/check_hidden_square.py", "hidden-square-checks.txt"),
    ("tracks/curves/check_degree_hierarchy.py", "degree-hierarchy-checks.txt"),
    ("tracks/curves/check_parameter_recovery.py", "parameter-recovery-checks.txt"),
    ("tracks/curves/check_discovery.py", "discovery-checks.txt"),
    ("tracks/curves/check_rigidity.py", "rigidity-checks.txt"),
    ("tracks/curves/check_cubic_five.py", "cubic-five-checks.txt"),
    ("tracks/curves/check_nodal_cubic.py", "nodal-cubic-checks.txt"),
    ("tracks/curves/check_connected.py", "connected-checks.txt"),
    ("tracks/curves/check_offcentre.py", "offcentre-checks.txt"),
    ("tracks/curves/check_rsa.py", "rsa-checks.txt"),
    ("tracks/curves/check_offset_bounds.py", "offset-checks.txt"),
    ("tracks/curves/check_tangent_cubics.py", "tangent-checks.txt"),
    ("tracks/curves/check_rational_coverage.py", "coverage-checks.txt"),
    ("tracks/curves/check_concentration.py", "concentration-checks.txt"),
    ("tracks/curves/check_five_sieve.py", "five-sieve-checks.txt"),
    ("tracks/curves/check_fifth_prime.py", "fifth-prime-checks.txt"),
    ("tracks/curves/check_moving_fifth.py", "moving-fifth-checks.txt"),
    ("tracks/curves/check_fifth_completions.py", "completion-checks.txt"),
    ("tracks/curves/check_private.py", "private-checks.txt"),
    ("tracks/curves/check_square_divisors.py", "square-divisor-checks.txt"),
    ("tracks/curves/check_fourth.py", "fourth-checks.txt"),
    ("tracks/curves/check_private_orders.py", "order-checks.txt"),
    ("tracks/tensor/check_prefix_transition.py", "prefix-transition-checks.txt"),
    ("tracks/tensor/check_shrinking.py", "shrinking-checks.txt"),
)


def main():
    for path, output in CASES:
        script = ROOT / path
        reference = script.with_name(output)
        expected = reference.read_text(encoding="utf-8").splitlines(keepends=True)
        run = subprocess.run(
            [sys.executable, "-E", script.name], cwd=script.parent,
            check=True, stdout=subprocess.PIPE, text=True,
        )
        actual = run.stdout.splitlines(keepends=True)
        if expected != actual:
            raise SystemExit("".join(unified_diff(expected, actual, output, path)))
        print("PASS", path)


if __name__ == "__main__":
    main()
