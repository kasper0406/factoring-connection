"""Public-parameter evaluators for the balanced first window of an elliptic logarithm."""
from math import gcd, isqrt

from flint import fmpz, fmpz_mod_poly_ctx


def balanced_order(n):
    return 2 * (isqrt(2*n) // 2)


def scaled_derivative(n, a, b, u, m):
    """Exact N*[z^m] K_u modulo N for distinct odd primes p<q<m<2p."""
    ring = fmpz_mod_poly_ctx(n)
    x = ring.gen()
    stop = m - 1
    half = m // 2
    density = (1 + a*x**4 + b*x**6).inverse_sqrt_trunc(stop)
    binomial = (1+x).pow_trunc(n, m)
    impulses = ring([density[i] * binomial[i+1] for i in range(stop)])
    # A nonzero impulse starts at degree p-1. Only these low, unit
    # integration denominators can enter the coefficient after multiplication.
    low = ring([density[i] * pow(i+1, -1, n) for i in range(half)])
    inverse = low.inverse_series_trunc(half)
    geometric = (1-u*x**2).inverse_series_trunc(half)
    weight = (inverse.pow_trunc(m+1, half) * geometric**2).truncate(half)
    return (-2 * int((weight * impulses)[m-2])) % n


def step_matrix(j, a, b):
    odd = 2*j + 1
    denominator = 2*j*odd
    two_back = -2*a*(j-1)
    three_back = -b*(2*j-3)
    zero = 0*j
    return (
        (zero, odd*two_back, odd*three_back, zero),
        (denominator, zero, zero, zero),
        (zero, denominator, zero, zero),
        (zero, two_back, three_back, denominator),
    )


def block_matrix(offset, lo, hi, a, b):
    if hi - lo == 1:
        return step_matrix(offset + lo, a, b)
    mid = (lo+hi)//2
    left = block_matrix(offset, lo, mid, a, b)
    right = block_matrix(offset, mid, hi, a, b)
    return tuple(tuple(sum(v*w for v, w in zip(row, col)) for col in zip(*left))
                 for row in right)


def hasse_sum(n, a, b, m):
    """N times the truncated elliptic logarithm at 1, for q<m<2p."""
    modulus = n*n
    steps = (m-2)//2
    width = max(1, isqrt(steps))
    blocks = steps//width
    ring = fmpz_mod_poly_ctx(modulus)
    symbolic = block_matrix(ring.gen(), 1, width+1, a, b)
    points = [i*width for i in range(blocks)]
    entries = [v.multipoint_evaluate(points) for row in symbolic for v in row]
    state = [1, 0, 0, 1]  # a_0, a_-1, a_-2, and S_0.
    denom = 1

    def apply(flat):
        nonlocal state, denom
        state = [sum(int(flat[4*i+j])*state[j] for j in range(4)) % modulus
                 for i in range(4)]
        denom = denom * int(flat[15]) % modulus

    for flat in zip(*entries):
        apply(flat)
    for j in range(blocks*width+1, steps+1):
        apply(tuple(v for row in step_matrix(j, a, b) for v in row))
    # The common state denominator is (m-1)!, divisible by N exactly
    # once at each prime. Its quotient by N is a unit modulo N.
    if denom % n or gcd(denom//n, n) != 1:
        raise ValueError("the denominator does not have the required valuations")
    return state[3] * pow(denom//n, -1, n) % n


def factor_balanced(n, rng):
    """Split N=pq, with odd primes 5<=p<q<2p, using only N and random draws."""
    root = isqrt(8*n+1)
    if root*root == 8*n+1:
        candidate = (root+1)//4
        if 1 < candidate < n and n % candidate == 0:
            return candidate
    m = balanced_order(n)
    inv_three = pow(3, -1, n)
    while True:
        lam = rng.randrange(n)
        divisor = gcd(lam*(lam-1), n)
        if 1 < divisor < n:
            return divisor
        if divisor == n:
            continue
        shift = (1+lam)*inv_three % n
        a = (lam-3*shift**2) % n
        b = (lam*shift-2*shift**3) % n
        original = hasse_sum(n, a, b, m)
        divisor = gcd(original, n)
        if 1 < divisor < n:
            return divisor
        if divisor == 1:
            break
    while True:
        d = rng.randrange(n)
        divisor = gcd(d, n)
        if 1 < divisor < n:
            return divisor
        if fmpz(d).jacobi(n) == -1:
            twisted = hasse_sum(n, a*d**2 % n, b*d**3 % n, m)
            return gcd(original+twisted, n)
