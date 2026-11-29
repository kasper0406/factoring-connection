"""Local checks for squarefree CM fibers and an adaptive derivative order.

Run with python-flint on PYTHONPATH. Known primes score the output. The two
functions that preprocess the algebra and compute the gcd take only public data.
"""

from math import comb, gcd
from pathlib import Path
from random import Random
import sys

from flint import fmpz_mod_poly_ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check_cm_derivative_value import legendre_cm_algebra
from elliptic_resolvent import derivative_value


def squarefree_relation(n, relation):
    """Return (proper factor, None) or (1, relation squarefree in every prime fiber).

    A caller removes prime factors at most deg(relation) before this routine.
    """
    a, b = relation, relation.derivative()
    while b:
        lead = int(b.leading_coefficient())
        factor = gcd(n, lead)
        if factor > 1:
            return factor, None
        b = b * pow(lead, -1, n)
        a, b = b, a % b
    quotient, remainder = divmod(relation, a)
    assert not remainder
    return 1, quotient


def order_gcd(n, base, reduced, scale, u):
    result = derivative_value(base, reduced, 2*scale + 1, u)
    return gcd(n, *map(int, result))


def symbolic_value(base, reduced, order):
    """The earlier direct differentiation, with a supplied monic relation."""
    lam = base.gen() % reduced
    coeffs = [base(2)]
    for _ in range((order - 1) // 2):
        new = [base.zero() for _ in range(len(coeffs) + 1)]
        for j, c in enumerate(coeffs):
            lc = (lam*c) % reduced
            if j:
                new[j-1] += 2*j*(2*j+1)*lc
            new[j] -= 4*(j+1)**2*(c+lc)
            new[j+1] += 2*(2*j+3)*(j+2)*c
        coeffs = new
    return coeffs


def evaluate(coeffs, base, u):
    value = base.zero()
    for c in reversed(coeffs):
        value = u*value+c
    return value


def sign(a, p):
    v = pow(a, (p-1)//2, p)
    return -1 if v == p-1 else v


def adaptive_probe(n, discriminants, max_scale, seed):
    """Demonstrate public doubling with a user-specified finite menu and stopping budget."""
    rng = Random(seed)
    curves = []
    for disc in discriminants:
        base, relation = legendre_cm_algebra(n, disc)
        for j in range(2, relation.degree()+1):
            g = gcd(j,n)
            if 1 < g < n:
                return g, "small factor", 0
        g, red = squarefree_relation(n,relation)
        if g > 1:
            return g, "Euclidean pivot", 0
        curves.append((base,red))
    scale = 1
    while scale <= max_scale:
        for base,red in curves:
            for _ in range(3):
                g = order_gcd(n,base,red,scale,rng.randrange(n))
                if 1 < g < n:
                    return g, "derivative", 2*scale+1
        scale *= 2
    return 1, "budget exhausted", 0


def check():
    # The guard p > degree is deliberately enforced in the actual CM trials.
    primes = [13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79]
    discriminants = [-7,-23,-31,-47,-71]
    trials = 0
    pivot_factors = 0
    counts = []
    for i, p in enumerate(primes):
        for q in primes[i+1:]:
            n = p*q
            for disc in discriminants:
                if (sign(disc,p),sign(disc,q)) != (-1,1):
                    continue
                base, f = legendre_cm_algebra(n, disc)
                if f.degree() >= p:
                    continue
                factor, red = squarefree_relation(n, f)
                if factor > 1:
                    assert n % factor == 0 and factor < n
                    pivot_factors += 1
                    continue
                for s in (p,q):
                    field = fmpz_mod_poly_ctx(s)
                    fr = field(list(map(int,f)))
                    image = field(list(map(int, red)))
                    assert image == fr // fr.gcd(fr.derivative())
                    assert image.gcd(image.derivative()).is_one()
                    h = (s-1)//2
                    hasse = field([comb(h,j)**2 for j in range(h+1)]) % image
                    if s == p:
                        assert not hasse
                    else:
                        assert image.gcd(hasse).is_one()
                scale = 1 << (((p-1)//2 - 1).bit_length())
                order = 2*scale+1
                coeffs = symbolic_value(base,red,order)
                readings=[gcd(n,*map(int,evaluate(coeffs,base,u))) for u in range(q)]
                assert all(g%p == 0 for g in readings)
                hits = readings.count(p)
                assert 2*hits > q
                if trials % 17 == 0:
                    for u in (0,3):
                        assert order_gcd(n,base,red,scale,u) == readings[u]
                counts.append((hits/q,n,disc,order,hits,q,red.degree()))
                trials += 1
    print("oriented CM tests",trials,"early gcds",pivot_factors)
    print("smallest observed proper-factor fraction",min(counts))

    # Larger controls measure squarefree-preprocessing hits alone.
    # Primality and orientation are used only to label the cohort.
    from flint import fmpz
    large = [s for s in range(10_000,10_200) if fmpz(s).is_prime()]
    pivot_tests = large_hits = 0
    for i,p in enumerate(large):
        for q in large[i+1:]:
            for disc in discriminants:
                if (sign(disc,p),sign(disc,q)) == (-1,1):
                    n = p*q
                    base, f = legendre_cm_algebra(n,disc)
                    g, _ = squarefree_relation(n,f)
                    large_hits += g > 1
                    pivot_tests += 1
    print("larger oriented pivot controls",large_hits,"of",pivot_tests)
    outcome = adaptive_probe(101*1009,[-7],128,42)
    assert outcome[0] in (101,1009)
    print("public adaptive example",outcome)

    # Asymmetric multiplicities themselves yield a factor via the Euclidean pivots.
    n=13*17
    base=fmpz_mod_poly_ctx(n)
    x=base.gen()
    assert squarefree_relation(n,(x-1)*(x-14))[0] == 13
    # Identical multiplicity profiles can be removed over a nonsquarefree modulus.
    n=13**2 * 17
    base=fmpz_mod_poly_ctx(n)
    x=base.gen()
    factor, red=squarefree_relation(n,(x-1)**3*(x-3)**2)
    assert factor == 1 and red == (x-1)*(x-3)
    print("degree-drop and repeated-prime controls passed")


if __name__ == "__main__":
    check()
