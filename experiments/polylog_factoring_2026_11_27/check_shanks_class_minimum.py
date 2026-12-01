"""Check the unbounded minimum and widened decoder on known and PARI-certified classes."""
import argparse
import ast
from collections import defaultdict
from math import gcd
import subprocess

from flint import fmpz_mat
from sympy import primerange

from check_shanks_small_class_ideals import coprime_copy
from check_shanks_split_seeds import cubic
from shanks_class_minimum import class_minimum
from shanks_principal_generator import root_ideal
from shanks_small_class_ideals import ideal_basis, power_grid, product_ideal, small_class_ideals


def check_noise():
    p, q = 263, 269
    n = p*q
    t = (n**5-3)//2
    ell, r = next((ell, r) for ell in primerange(5, 258)
                  if gcd(ell, n*(t*t+3*t+9)) == 1
                  for r in range(ell) if cubic(r, t) % ell == 0)
    modulus = ell
    while modulus <= q:
        modulus *= ell
        derivative = 3*r*r-2*t*r-(t+3)
        r = (r-cubic(r, t)*pow(derivative, -1, modulus)) % modulus
    auxiliary = ideal_basis(root_ideal(modulus, r))
    target = product_ideal(t, root_ideal(p, 1), auxiliary)
    masked = product_ideal(t, coprime_copy(t, n, p, 1), auxiliary)
    assert gcd(n, int(fmpz_mat(masked).det())) == 1
    assert n < p*modulus and (p*modulus)**3 < 2*t+3
    assert not small_class_ideals(t, masked, n-1, power_base=n)
    assert small_class_ideals(t, masked, p*modulus, power_base=n) == [target]
    assert len(power_grid(n)) == 91
    print(f"n={n}: the supplied perturbed class gave index {p*modulus} and factor {p}.")
    assert class_minimum(t, masked) == (p*modulus, target)


def check_pari(gp):
    program = """
run(t) = {my(b=bnfinit(x^3-t*x^2-(t+3)*x-1), a=ideallist(b,50)); if(b.index!=1 || !bnfcertify(b), error("uncertified field")); print([t,b.no]); for(m=1,#a, for(j=1,#a[m], my(i=a[m][j]); print([t,Vec(bnfisprincipal(b,i,0)),m,vector(3,c, vector(3,k,polcoef(lift(nfbasistoalg(b,i[,c])),k-1)))])));};
for(i=1,4,run([9,11,16,17][i]))
"""
    proc = subprocess.run([gp, "-fq"], input=program, text=True, capture_output=True, check=True)
    if proc.stderr.strip():
        raise RuntimeError(proc.stderr)
    grouped, orders = defaultdict(list), {}
    for line in proc.stdout.splitlines():
        record = ast.literal_eval(line)
        if len(record) == 2:
            t, size = record
            orders[t] = size
        else:
            t, label, m, rows = record
            grouped[t, tuple(label)].append((m, ideal_basis(rows)))
    assert len(orders) == 4
    for t, size in orders.items():
        classes = [values for (parameter, _), values in grouped.items() if parameter == t]
        assert len(classes) == size
        for values in classes:
            expected = min(m for m, _ in values)
            representative = max(values)[1]
            minimum, ideal = class_minimum(t, representative)
            assert minimum == expected and (minimum, ideal) in values
        print(f"t={t}: matched all {size} certified classes against every ideal through index 50.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--gp", help="path to PARI/GP to run the independent class-group check")
    args = parser.parse_args()
    check_noise()
    if args.gp:
        check_pari(args.gp)
