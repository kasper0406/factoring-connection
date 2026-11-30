"""Parity vectors and exact congruences of squares for a mix of CADO cubic sieve rows."""

from functools import lru_cache
from hashlib import sha256
from math import gcd, isqrt, prod
import subprocess

from gmpy2 import next_prime

from check_cubic_quadratic_rows import corrected_labels, rational, roots
from check_free_relation_supply import G0, G1, LC, N, dependencies


@lru_cache(maxsize=128)
def quadratic_values(u, v):
    _, repairs = corrected_labels(u, v)
    multiplier = prod(repairs)
    return 2, multiplier*rational(u, v), (multiplier*v*LC**2, multiplier*u*LC, multiplier)


def values(row):
    kind, a, b = row
    if kind == 'linear':
        return 1, G1*a+G0*b, (LC*a, -b, 0)
    if kind == 'free':
        return 0, a, (a, 0, 0)
    assert kind == 'quadratic'
    return quadratic_values(a, b)


def character_probes():
    probes = []
    q = 2**20
    while len(probes) < 24:
        q = int(next_prime(q))
        if roots(q):
            probes.append((q, LC*roots(q)[0] % q))
    return probes


def words(rows, signatures):
    columns = {}
    probes = character_probes()
    for row, labels in zip(rows, signatures, strict=True):
        degree, rat, (c0, c1, c2) = values(row)
        flags = degree % 2 | (int(rat < 0) << 1)
        for j, (q, z) in enumerate(probes):
            x = (c0+z*(c1+z*c2)) % q
            assert x
            flags |= int(pow(x, (q-1)//2, q) != 1) << (j+2)
        parity = sum(1 << columns.setdefault(label, len(columns)) for label in labels)
        yield (parity << (len(probes)+2)) | flags


def certificate(rows, trace, first_fresh, gp):
    selected = [row for i, row in enumerate(rows) if trace >> i & 1]
    degree = 0
    numerator = 1
    gp_lines = ['F=z^3-7242307*z^2-409425594*4360*z+75373959318*4360^2;',
                'nf=nfinit(F); Z=Mod(z,F); A=1;']
    for row in selected:
        weight, rat, (c0, c1, c2) = values(row)
        degree += weight
        numerator *= rat
        gp_lines.append(f'A*=({c0}+({c1})*Z+({c2})*Z^2);')
    assert degree % 2 == 0 and numerator > 0 and isqrt(numerator)**2 == numerator
    assert gcd(G1*LC, N) == 1
    x = isqrt(numerator)*pow(LC*pow(G1, -1, N) % N, degree//2, N) % N
    gp_lines += ['if(!nfeltissquare(nf,A,&S),print("NO");quit);',
                 's=lift(nfbasistoalg(nf,S));',
                 'if(Mod(s,F)^2!=A,error("wrong algebraic root"));',
                 f'n={N}; m=Mod({-LC*G0},n)/{G1};',
                 'if(gcd(denominator(s),n)!=1,error("nonunit denominator"));',
                 'print(lift(subst(s,z,m)));']
    run = subprocess.run([gp, '-qf', '-s', '100000000'], input='\n'.join(gp_lines)+'\n',
                         capture_output=True, text=True, check=True)
    if run.stderr:
        raise ValueError(run.stderr)
    if run.stdout.strip() == 'NO':
        return dict(exact_square=False)
    y = int(run.stdout.strip())
    assert gcd(x*y, N) == 1 and (x*x-y*y) % N == 0
    return dict(exact_square=True, x=x, y=y, gcd_minus=gcd(x-y, N), gcd_plus=gcd(x+y, N),
                row_count=len(selected), fresh_linear=sum(row[0] == 'linear' for i, row in
                    enumerate(rows) if i >= first_fresh and trace >> i & 1),
                support_sha256=sha256('\n'.join(f'{k},{a},{b}' for k,a,b in selected).encode()).hexdigest())


def analyze(pool, old_rows, old_signatures, quadratics, quad_signatures, gp, check):
    linear = list(pool)
    rows = old_rows+linear+quadratics
    labels = old_signatures+[pool[row] for row in linear]+quad_signatures
    linear_end = len(old_rows)+len(linear)
    old_count = fresh_count = exact_linear = splitting_linear = 0
    transcript = sha256()
    mixed, checked_linear, checked_quads = [], [], []
    for dep in dependencies(words(rows, labels)):
        length = dep.bit_length()
        if length <= len(old_rows):
            old_count += 1
        elif length <= linear_end:
            fresh_count += 1
            if check == 'all':
                cert = certificate(rows, dep, len(old_rows), gp)
                if cert['exact_square']:
                    exact_linear += 1
                    splitting_linear += int(1 < cert['gcd_minus'] < N)
                    transcript.update(bytes.fromhex(cert['support_sha256']))
                if len(checked_linear) < 3:
                    checked_linear.append(cert)
        else:
            mask = dep >> linear_end
            mixed.append(mask)
            if check in ('all', 'quadratics'):
                checked_quads.append(dict(quadratic_mask=mask, **certificate(rows, dep, len(old_rows), gp)))
    return dict(fresh_linear=len(linear), base_nullity=old_count, added_linear_nullity=fresh_count,
                linear_basis_checked=fresh_count if check == 'all' else 0,
                exact_linear_basis=exact_linear, splitting_linear_basis=splitting_linear,
                checked_support_digest=transcript.hexdigest(), quadratic_masks=mixed,
                linear_certificate_examples=checked_linear, quadratic_certificates=checked_quads)
