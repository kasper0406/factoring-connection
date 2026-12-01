"""Check the effect of classical scalar relations on archived C30 and C61 sieves."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from math import gcd, isqrt, prod
from pathlib import Path
import subprocess

from flint import fmpz_mod_poly_ctx, fmpz_poly
from gmpy2 import next_prime
from check_sieve_ideal_repair import archive_filter, norm, rank, read_pair

# Pinned CADO cubic. The certificate uses the monic generator z = LC * theta.
CUBIC = (75373959318, -409425594, -7242307, 4360)
G0, G1 = -565818595, 7325003
N = 1000000008500000023430000020691
LC = CUBIC[-1]


def fixture_rows(path):
    assert sha256(path.read_bytes()).hexdigest() == '74b53604542caa77bcf6caa088bfaa019971e1bcd9e00c680e25c703989d0b6a'
    ordinary, free = [], []
    with gzip.open(path, 'rt') as data:
        for line in data:
            if line.startswith('#'):
                continue
            point, entries = line.strip().split(':')
            a, b = [int(x, 16) for x in point.split(',')]
            word = 0
            for entry in entries.split(','):
                word ^= 1 << int(entry, 16)
            (ordinary if b else free).append((a, b, word))
    ordinary.sort(key=lambda row: sha256(f'{row[0]},{row[1]}'.encode()).digest())
    return ordinary, sorted(free)


def dependencies(words):
    """Track each elimination as a subset of the input rows."""
    basis = {}
    for index, word in enumerate(words):
        trace = 1 << index
        while word:
            pivot = word.bit_length()
            if pivot not in basis:
                basis[pivot] = (word, trace)
                break
            column, subset = basis[pivot]
            word ^= column
            trace ^= subset
        else:
            yield trace


def augmented_words(rows):
    probes = []
    q = 2**20
    while len(probes) < 16:
        q = int(next_prime(q))
        roots = fmpz_mod_poly_ctx(q)(list(CUBIC)).roots()
        if roots:
            probes.append((q, min(int(r) for r, _ in roots)))
    for a, b, word in rows:
        flags = int(bool(b)) | (int(G1*a+G0*b < 0) << 1)
        for i, (q, r) in enumerate(probes):
            value = (LC*(a-b*r) if b else a) % q
            assert value and pow(value, q-1, q) == 1
            flags |= int(pow(value, (q-1)//2, q) != 1) << (2+i)
        yield (word << 18) | flags


def certify_split(rows, dep, gp):
    taken = [(a, b) for i, (a, b, _) in enumerate(rows) if dep >> i & 1]
    ordinary = sum(b != 0 for _, b in taken)
    rat = prod(G1*a+G0*b if b else a for a, b in taken)
    assert ordinary % 2 == 0 and rat > 0 and isqrt(rat)**2 == rat
    assert gcd(G1*LC, N) == 1
    x = isqrt(rat)*pow(LC*pow(G1, -1, N) % N, ordinary//2, N) % N
    commands = ['F=z^3-7242307*z^2-409425594*4360*z+75373959318*4360^2;',
                'nf=nfinit(F); Z=Mod(z,F); A=1;']
    for a, b in taken:
        commands.append(f'A*=({LC*a}-({b})*Z);' if b else f'A*={a};')
    # All arithmetic, including the square in the cubic number field, is exact.
    commands += ['if(!nfeltissquare(nf,A,&S),print("NON_SQUARE");quit);',
                 's=lift(nfbasistoalg(nf,S));',
                 'if(Mod(s,F)^2!=A,error("incorrect algebraic square root"));',
                 f'n={N}; m=Mod({-LC*G0},n)/{G1};',
                 'if(gcd(denominator(s),n)!=1,error("nonunit denominator"));',
                 'print(lift(subst(s,z,m)));']
    run = subprocess.run([gp, '-qf', '-s', '100000000'], input='\n'.join(commands)+'\n',
                         capture_output=True, text=True, check=True)
    assert not run.stderr, run.stderr
    if run.stdout.strip() == 'NON_SQUARE':
        return None
    y = int(run.stdout.strip())
    assert (x*x-y*y) % N == 0
    d = gcd(x-y, N)
    return dict(ordinary=ordinary, free=len(taken)-ordinary, x=x, y=y, gcd=d)


def check_cubic(path, gp):
    ordinary, free = fixture_rows(path)
    for k in (2050, 2100, 2150, len(ordinary)):
        base = [w for _, _, w in ordinary[:k]]
        words = [w for _, _, w in free]
        deps = list(dependencies(base+words))
        bare = sum(1 for _ in dependencies(base))
        print(json.dumps(dict(sample='c30', ordinary=k, free=len(free), bare_nullity=bare,
                              with_free_nullity=len(deps))))
        if k != 2100:
            continue
        # No one- or two-free-row combination lies in the ordinary span.
        basis = {}
        for word in base:
            while word and word.bit_length()-1 in basis:
                word ^= basis[word.bit_length()-1]
            if word:
                basis[word.bit_length()-1] = word
        residues = []
        for word in words:
            for j in sorted(basis, reverse=True):
                if word >> j & 1:
                    word ^= basis[j]
            residues.append(word)
        assert 0 not in residues and len(set(residues)) == len(residues)
        rows = ordinary[:k]+free
        signed = list(dependencies(augmented_words(rows)))
        for i, dep in enumerate(signed):
            cert = certify_split(rows, dep, gp)
            if cert and 1 < cert['gcd'] < N:
                print(json.dumps(dict(sample='c30_split', n=N, augmented_nullity=len(signed),
                                      dependency_index=i, **cert)))
                break
        else:
            raise ValueError('no split found')


def check_quartic(poly, rels):
    _, f, g = read_pair(poly.read_text().splitlines())
    bad = abs(f[-1]*int(fmpz_poly(list(f)).discriminant()))
    with rels.open() as stream:
        assert archive_filter(stream, f, g, bad)['core'] == 0
    rows = []
    registered = set()
    for line in rels.read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        point, rat, alg = line.split(':')
        a, b = map(int, point.split(','))
        rp, ap = ([int(x, 16) for x in s.split(',')] for s in (rat, alg))
        assert prod(rp) == abs(g[1]*a+g[0]*b) and prod(ap) == abs(norm(f, a, b))
        row = {('r', p) for p, e in Counter(rp).items() if e % 2}
        row.update(('a', p, a*pow(b, -1, p) % p) for p, e in Counter(ap).items()
                   if e % 2 and bad % p)
        registered.update(row)
        rows.append(row)
    overlap = Counter()
    eligible = []
    p = 1
    for cap in (78682, 2**18):
        while (q := int(next_prime(p))) <= cap:
            p = q
            if bad % p == 0:
                continue
            roots = fmpz_mod_poly_ctx(p)(list(f)).roots()
            if len(roots) != 4:
                continue
            labels = {('r', p)} | {('a', p, int(r)) for r, _ in roots}
            overlap[len(labels & registered)] += 1
            if labels <= registered:
                eligible.append(labels)
        print(json.dumps(dict(sample='c61', ordinary=len(rows), cap=cap, free=sum(overlap.values()),
                              support_overlap=dict(sorted(overlap.items())), all_seen=len(eligible),
                              nullity=len(rows)+len(eligible)-rank(rows+eligible, 0))))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('c30_purged', type=Path)
    parser.add_argument('c61_poly', type=Path)
    parser.add_argument('c61_rels', type=Path)
    parser.add_argument('--gp', default='gp')
    args = parser.parse_args()
    check_cubic(args.c30_purged, args.gp)
    check_quartic(args.c61_poly, args.c61_rels)
