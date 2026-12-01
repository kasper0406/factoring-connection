"""Reproduce the promised-norm reduction. PARI/GP is optional for fresh witnesses."""
import argparse
from fractions import Fraction
from math import gcd, lcm
from random import Random
import subprocess

from sympy import Matrix, isprime

from check_shanks_split_seeds import cubic, roots_from_seed, split_seed


def fcoeff(t):
    return [-1, -t-3, -t, 1]


def multiply(a, b, t):
    coeff = [0]*5
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            coeff[i+j] += u*v
    for i in (4, 3):
        for j, c in enumerate(fcoeff(t)[:3]):
            coeff[i-3+j] -= c*coeff[i]
    return coeff[:3]


def multiplication_matrix(a, t):
    return Matrix([multiply(a, b, t) for b in ([1, 0, 0], [0, 1, 0], [0, 0, 1])]).T


def primitive_vector(coords):
    denom = lcm(*(x.denominator for x in coords))
    ints = [int(x*denom) for x in coords]
    content = gcd(*ints)
    return [x//content for x in ints]


def trimmed(poly, n):
    poly = [x % n for x in poly]
    while poly and not poly[-1]:
        poly.pop()
    return poly


def divide_monic(poly, divisor, n):
    rem = trimmed(poly, n)
    quotient = [0]*max(0, len(rem)-len(divisor)+1)
    while len(rem) >= len(divisor):
        shift = len(rem)-len(divisor)
        lead = rem[-1]
        quotient[shift] = lead
        for i, coeff in enumerate(divisor):
            rem[shift+i] -= lead*coeff
        rem = trimmed(rem, n)
    return trimmed(quotient, n), rem


def factor_or_root(n, t, beta):
    f = fcoeff(t)
    a, b = trimmed(f, n), trimmed(beta, n)
    assert b
    while b:
        g = gcd(b[-1], n)
        if g != 1:
            return "factor", g
        scale = pow(b[-1], -1, n)
        b = [c*scale % n for c in b]
        a, b = b, divide_monic(a, b, n)[1]
    if len(a) == 3:
        a, rem = divide_monic(f, a, n)
        assert not rem
    assert len(a) == 2 and a[1] == 1
    root = -a[0] % n
    assert cubic(root, t) % n == 0
    return "root", root


def factor_from_private_seed(n, seed, outcome):
    kind, value = outcome
    if kind == "factor":
        return value
    for other in roots_from_seed(n, seed):
        d = gcd(other-value, n)
        if 1 < d < n:
            return d
    return None


def pad(n, t, rng):
    """The large prime range used in the proof. SymPy screens candidates in this check."""
    modulus = 27*(t*t+3*t+9)
    inverse = pow(n, -1, modulus)
    bits = max(16, (2*modulus*n).bit_length())
    top = 1 << (bits*bits)
    trials = 0
    while True:
        unit = rng.randrange(1, modulus)
        if gcd(unit, modulus) != 1:
            continue
        cls = inverse*pow(unit, 3, modulus) % modulus
        candidate = cls + modulus*rng.randrange((top-cls)//modulus+1)
        trials += 1
        if candidate > n and isprime(candidate):
            return candidate, unit, trials


def check_witness(n, t, prime, unit, coords):
    modulus = 27*(t*t+3*t+9)
    assert gcd(modulus, unit) == 1 and (n*prime-unit**3) % modulus == 0
    assert isprime(prime) and prime > n
    assert multiplication_matrix(coords, t).det() == n*prime
    beta = primitive_vector(coords)
    outcome = factor_or_root(n, t, beta)
    roots = [x for x in range(n) if cubic(x, t) % n == 0]
    for x in roots:
        assert split_seed(n, x) == (None, t)
    splits = [factor_from_private_seed(n, x, outcome) for x in roots]
    assert all(d is None or (1 < d < n and n % d == 0) for d in splits)
    assert sum(d is not None for d in splits) == len(roots)-(3 if outcome[0]=='root' else 0)
    return len(roots), sum(d is not None for d in splits), outcome


def pari_witness(binary, n, t, prime):
    # isprime is enabled separately here to certify each fresh large padding prime.
    code = f"""t={t};p={prime};n={n};if(!isprime(p),error("composite padding"));
f=x^3-t*x^2-(t+3)*x-1;w=bnfisnorm(bnfinit(f),n*p,0);if(w[2]!=1,error("no witness"));
v=lift(w[1]);print(Str(polcoef(v,0),",",polcoef(v,1),",",polcoef(v,2)));
"""
    run = subprocess.run([binary, "-q", "-f"], input=code, capture_output=True,
                         text=True, check=True, timeout=120)
    if run.stderr:
        raise RuntimeError(run.stderr)
    return [Fraction(c.strip()) for c in run.stdout.strip().split(",")]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", help="path to PARI/GP to generate an additional norm witness")
    args = parser.parse_args()
    fixtures = [(-1, 377, 1511, [-103, -31, 45]), (0, 323, 647, [-139, -42, 50]),
                (6, 115, 7159, [-106, -109, 12]), (-1, 63713, 64553, [-1271, 1323, 514]),
                (-1, 16211, 16421, [673, -153, -592])]
    total, successes = 0, 0
    for t, n, prime, coeff in fixtures:
        roots, splits, outcome = check_witness(n, t, prime, 1, list(map(Fraction, coeff)))
        print(f"n={n}, t={t}, padding={prime}: {outcome}, {splits}/{roots} splits.")
        total += roots
        successes += splits
    # Explicit denominator divisible by a hidden prime. Norm(theta-a) =
    # Norm(sigma(theta)-a), so multiplying by the quotient keeps the target.
    t, n, prime, coeff = fixtures[0]
    theta = Matrix([0, 1, 0])
    theta_inverse = multiplication_matrix([0, 1, 0], t).inv()[:, 0]
    sigma_theta = -Matrix([1, 0, 0])-theta_inverse
    shift = next(a for a in range(13) if cubic(a, t) % 13 == 0)
    scalar = Matrix([shift, 0, 0])
    twisted = (multiplication_matrix(list(sigma_theta-scalar), t).inv()
               * multiplication_matrix(list(theta-scalar), t) * Matrix(coeff))
    coords = [Fraction(x) for x in twisted]
    denom = lcm(*(x.denominator for x in coords))
    assert gcd(n, denom) > 1
    roots, splits, outcome = check_witness(n, t, prime, 1, coords)
    print(f"Fractional witness, denominator {denom}: {outcome}, {splits}/{roots} splits.")
    # f_6(X+2) is Eisenstein at seven; 115 is a noncube unit modulo seven.
    assert all(cubic(z+2, 6) == z**3-21*z-35 for z in range(4))
    assert cubic(2, 6) == -35 and cubic(2, 6) % 49 != 0 and pow(115, 2, 7) != 1
    print(f"Integral fixtures: {successes}/{total} planted roots gave proper factors.")
    if args.gp:
        t, n = 6, 115
        prime, unit, trials = pad(n, t, Random(2026112811))
        coords = pari_witness(args.gp, n, t, prime)
        roots, splits, outcome = check_witness(n, t, prime, unit, coords)
        print(f"Fresh {prime.bit_length()}-bit certified padding prime in {trials} trials: "
              f"{outcome}, {splits}/{roots} splits.")


if __name__ == "__main__":
    main()
