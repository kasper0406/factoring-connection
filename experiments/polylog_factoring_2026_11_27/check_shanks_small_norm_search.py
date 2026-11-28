"""Check the factor-free large-parameter integral norm search."""
from itertools import product
from math import gcd
from random import Random

from check_promised_cubic_norms import factor_or_root, multiplication_matrix
from check_shanks_split_seeds import roots_from_seed
from shanks_small_norm_search import direct, norm, reverse


def coeffs(t, r, s, v):
    return [r+(t+2)*v, s+t*v, -v]


def check_polynomials():
    rng = Random(2026112812)
    for _ in range(200):
        r, s, v = [rng.randrange(-12, 13) for _ in range(3)]
        t = rng.randrange(7, 150)
        assert norm(t, r, s, v) == multiplication_matrix(coeffs(t, r, s, v), t).det()
        slope = rng.choice([0, s, v])
        vals = [norm(j, r-slope*j, s, v) for j in range(4)]
        assert vals[3]-3*vals[2]+3*vals[1]-vals[0] == 0


def check_search():
    for target in (35, 77, 115, 143):
        ratio = 5
        answers = reverse(target, ratio)
        # Independent brute enumeration inside a coefficient box.
        for t in range(max(7, (target+ratio-1)//ratio), target+1):
            witnesses = [(r,s,v) for r,s,v in product(range(-6, 7), range(-2, 3),
                                                       range(-2, 3))
                         if norm(t,r,s,v) == target]
            if witnesses:
                assert t in answers
        if target == 35:
            for t in range(7, 21):
                assert bool(direct(target, t)) == (t in answers)
        for t in answers:
            direct_witnesses = direct(target, t)
            assert answers[t] & direct_witnesses
    cases = [115, 323, 377, 1009*2017, 1000000007*1000000009]
    for n in cases:
        result = reverse(n, 16)
        split = set()
        orbit_counts = []
        for t, reps in sorted(result.items()):
            ram = gcd(t*t+3*t+9, n)
            if ram != 1:
                if ram < n:
                    split.add(ram)
                continue
            orbits = set()
            for r, s, v in reps:
                kind, val = factor_or_root(n, t, coeffs(t, r, s, v))
                if kind == "factor":
                    split.add(val)
                else:
                    orbits.add(min(roots_from_seed(n, val)))
            orbit_counts.append(len(orbits))
            for a in orbits:
                for b in orbits:
                    for z in roots_from_seed(n,b):
                        d = gcd(a-z,n)
                        if 1 < d < n:
                            split.add(d)
        assert (n-3)//2 in result
        assert all(n % d == 0 and 1 < d < n for d in split)
        print(f"n={n}: {len(result)} parameters at ratio 16; "
              f"distinct root orbits per unramified parameter {orbit_counts}; "
              f"verified divisors {sorted(split)}.")


if __name__ == "__main__":
    check_polynomials()
    check_search()
