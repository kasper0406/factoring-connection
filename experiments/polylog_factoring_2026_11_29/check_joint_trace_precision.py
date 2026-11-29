"""Decode several noisy twist pairs. The experiment uses known primes to supply the samples."""
from argparse import ArgumentParser
from functools import reduce
from itertools import product
from math import gcd
from random import Random
from subprocess import run

from flint import fmpz, fmpz_mat, fmpz_poly


def gp_lines(expressions):
    program = "\n".join("print(" + expr + ")" for expr in expressions)
    proc = run(["gp", "-q", "-f"], input=program, text=True, capture_output=True, check=True)
    if proc.stderr.strip():
        raise RuntimeError(proc.stderr)
    return proc.stdout.splitlines()


def factor_near_multiple(n, approximate, radius, k):
    """Univariate Coppersmith with a divisor at least sqrt(n)."""
    shifted = fmpz_poly([approximate, 1])
    for m in range(2, 2 * k + 4):
        # At the unknown root every polynomial is divisible by q**m.
        polynomials = [n**(m - i) * shifted**i for i in range(m)]
        top = shifted**m
        polynomials.extend(top.left_shift(j) for j in range(m))
        scales = [radius**j for j in range(2 * m)]
        rows = [[f[j] * scale for j, scale in enumerate(scales)] for f in polynomials]
        reduced = fmpz_mat(rows).lll()
        coefficients = [reduced[0, j] // scale for j, scale in enumerate(scales)]
        for root, _ in fmpz_poly(coefficients).roots():
            if abs(root) <= radius:
                factor = gcd(approximate + int(root), n)
                if 1 < factor < n:
                    return factor
    return None


def recover_from_branch(n, observations, error_bound):
    """Try to extract a verified factor from x_i = q*a_i + e_i with |e_i| <= error_bound."""
    pivot = max(range(len(observations)), key=lambda j: abs(observations[j]))
    x = [observations[pivot], *(u for j, u in enumerate(observations) if j != pivot)]
    if error_bound == 0:
        for value in x:
            factor = gcd(value, n)
            if 1 < factor < n:
                return factor
        return None
    if x[0] == 0:
        return None

    basis = [[error_bound, *x[1:]]]
    for j in range(1, len(x)):
        row = [0] * len(x)
        row[j] = -x[0]
        basis.append(row)
    _, transform = fmpz_mat(basis).lll(transform=True)
    direction = [int(transform[0, j]) for j in range(len(x))]
    common = reduce(gcd, direction, 0)
    direction = [v // common for v in direction]
    j = max(range(len(x)), key=lambda i: abs(direction[i]))
    size = abs(direction[j])
    near_multiple = (abs(x[j]) + size // 2) // size
    radius = (error_bound + size - 1) // size + 1
    # Keep a fixed margin in the small-root bound even on atypical samples.
    k = len(x)
    if radius**(8 * (k - 1)) > n**(2 * (k - 1) - 1) or near_multiple <= radius:
        return None

    return factor_near_multiple(n, near_multiple, radius, k)


def random_prime(rng, lo, hi):
    while True:
        candidate = rng.randrange(lo, hi) | 1
        if fmpz(candidate).is_prime():
            return candidate


def simulate(rng, k, exponent_num, exponent_den):
    p = random_prime(rng, 2**36, 2**37)
    q = random_prime(rng, 11 * p // 10, 3 * p // 2)
    n = p * q
    error_bound = int(fmpz(n**exponent_num).root(exponent_den))
    d = 2
    while fmpz(d).jacobi(n) != -1:
        d += 1
    curves = []
    while len(curves) < k:
        a, b = rng.randrange(n), rng.randrange(n)
        if gcd(4 * a**3 + 27 * b**2, n) == 1:
            curves.append((a, b))
    expressions = [f"ellap(ellinit([{a},{b}],{s}))" for a, b in curves for s in (p, q)]
    traces = list(map(int, gp_lines(expressions)))
    plus, minus, unsigned_pairs = [], [], []
    noise_peak = 0
    for ap, aq in zip(traces[::2], traces[1::2]):
        noise, twist_noise = [rng.randint(-error_bound, error_bound) for _ in range(2)]
        noise_peak = max(noise_peak, abs(noise), abs(twist_noise))
        trace = q * ap + p * aq
        twist_trace = int(fmpz(d).jacobi(p)) * q * ap + int(fmpz(d).jacobi(q)) * p * aq
        estimate = trace + noise
        twist = twist_trace + twist_noise
        plus.append((estimate + twist) // 2)
        minus.append((estimate - twist) // 2)
        magnitude = max(0, abs(trace) + noise)
        twist_magnitude = max(0, abs(twist_trace) + twist_noise)
        unsigned_pairs.append(((magnitude + twist_magnitude) // 2, abs(magnitude - twist_magnitude) // 2))

    def try_branches(branches):
        for branch in branches:
            factor = recover_from_branch(n, branch, error_bound)
            if factor:
                assert 1 < factor < n and n % factor == 0
                return factor
        return None

    signed_factor = try_branches([plus, minus])
    unsigned_factor = try_branches(product(*unsigned_pairs))
    return n, signed_factor, unsigned_factor, error_bound, noise_peak


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--trials", type=int, default=12)
    args = parser.parse_args()
    for k, num, den in ((3, 1, 3), (4, 3, 8)):
        rng = Random(20261129 + k)
        results = [simulate(rng, k, num, den) for _ in range(args.trials)]
        signed_wins = sum(bool(f) for _, f, _, _, _ in results)
        unsigned_wins = sum(bool(f) for _, _, f, _, _ in results)
        above = sum(noise**4 > n for n, _, _, _, noise in results)
        print(f"{k} pairs, noise radius N^({num}/{den}): {signed_wins}/{len(results)} signed splits, "
              f"{unsigned_wins}/{len(results)} unsigned splits, "
              f"maximum injected noise exceeded N^(1/4) on {above}/{len(results)} inputs")
        if results:
            print("First (N, signed divisor, unsigned divisor, error bound, maximum injected noise):", results[0])
