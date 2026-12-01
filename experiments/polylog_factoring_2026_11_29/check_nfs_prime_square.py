"""Test one forced prime-square root on the project's CADO polynomial and matched boxes."""

import argparse
from collections import Counter
from itertools import chain
from math import gcd, log2, prod

from flint import fmpz, fmpz_poly
from gmpy2 import mpz, primorial


def read_pair(lines):
    entries = dict(line.strip().split(':', 1) for line in lines if ':' in line)
    return (int(entries['n']), tuple(int(entries['c'+str(i)]) for i in range(5)),
            (int(entries['Y0']), int(entries['Y1'])))


def centered(value, modulus):
    return (value+modulus//2) % modulus - modulus//2


def rotate(f, g, u, v):
    c = list(f)
    c[0] += v*g[0]
    c[1] += u*g[0] + v*g[1]
    c[2] += u*g[1]
    return tuple(c)


def root_rotation(f, g, ell, r):
    """Centered u,v making f+(u*x+v)*g vanish mod ell^2 above the entire class r."""
    gr = g[0]+g[1]*r
    if gr % ell == 0:
        return None
    fr = sum(c*r**i for i, c in enumerate(f))
    df = sum(i*f[i]*r**(i-1) for i in range(1, len(f)))
    w = -fr*pow(gr, -1, ell*ell) % (ell*ell)
    u = centered(-(df+w*g[1])*pow(gr, -1, ell), ell)
    return u, centered(w-u*r, ell*ell)


def norm(f, a, b):
    c0, c1, c2, c3, c4 = f
    return (((c4*a+c3*b)*a+c2*b*b)*a+c1*b**3)*a+c0*b**4


def smooth_mask(values, prime_product):
    """Exact B-smoothness via a product tree and the primorial modulo each leaf."""
    if not values:
        return []
    leaves = [mpz(abs(n)) for n in values]
    if min(leaves) == 0:
        raise ValueError('zero norm in sieve box')
    layers = [leaves]
    while len(layers[-1]) > 1:
        xs = layers[-1]
        upper = [xs[i]*xs[i+1] for i in range(0, len(xs)-1, 2)]
        if len(xs) % 2:
            upper.append(xs[-1])
        layers.append(upper)
    rem = [prime_product % layers[-1][0]]
    for xs in reversed(layers[:-1]):
        rem = [rem[i//2] % v for i, v in enumerate(xs)]
    return [pow(r, v.bit_length(), v) == 0 for r, v in zip(rem, leaves)]


def stripped_log(value, small_product):
    value = abs(value)
    while (part := gcd(value, small_product)) > 1:
        value //= part
    return log2(value)


def compare_learned_routing(f, g, menu, ell):
    """Fit only a small-cofactor score, then freeze the rule for a disjoint region."""
    pr, pa = primorial(78682), primorial(111342)
    small = int(primorial(97))
    score = Counter()
    for b in range(1, 65):
        if b % ell == 0:
            continue
        inv_b = pow(b, -1, ell)
        points = [a for a in range(-8192, 8192) if gcd(a, b) == 1]
        rational = smooth_mask([g[1]*a+g[0]*b for a in points], pr)
        for a, ok in zip(points, rational):
            r = a*inv_b % ell
            if ok and r in menu:
                score[r] += (stripped_log(norm(menu[r], a, b), small)
                             - stripped_log(norm(f, a, b), small))
    selected = sorted(r for r in menu if score[r] < 0)
    print('classes selected by training cofactor size', selected, flush=True)
    totals = Counter()
    field_hits, eligible_hits, assignments = Counter(), Counter(), Counter()
    for b in range(1, 65):
        inv_b = pow(b, -1, ell) if b % ell else 0
        points = [a for a in chain(range(-106496, -40960), range(40960, 106496))
                  if gcd(a, b) == 1]
        rational = smooth_mask([g[1]*a+g[0]*b for a in points], pr)
        candidates = [a for a, ok in zip(points, rational) if ok]
        original = smooth_mask([norm(f, a, b) for a in candidates], pa)
        classes = [a*inv_b % ell if inv_b else -1 for a in candidates]
        eligible = [r in menu for r in classes]
        totals['eligible'] += sum(eligible)
        eligible_hits['original'] += sum(ok and use for ok, use in zip(original, eligible))
        assignments['original'] += sum(r in menu and r not in selected for r in classes)
        totals['rational smooth'] += len(candidates)
        totals['original'] += sum(original)
        for r, h in menu.items():
            alternative = smooth_mask([norm(h, a, b) for a in candidates], pa)
            field_hits[r] += sum(alternative)
            eligible_hits[r] += sum(ok and use for ok, use in zip(alternative, eligible))
            if r in selected:
                assignments[r] += classes.count(r)
                for actual, old, new in zip(classes, original, alternative):
                    if actual == r:
                        totals['switched'] += 1
                        totals['lost'] += int(old and not new)
                        totals['gained'] += int(new and not old)
    assert sum(assignments.values()) == totals['eligible']
    totals['routed'] = totals['original']-totals['lost']+totals['gained']
    print('untouched outer region', dict(totals))
    print('fresh fixed auxiliary yields', dict(field_hits))
    randomized = (totals['original'] - eligible_hits['original']
                  + sum(n*eligible_hits[r] for r, n in assignments.items())/totals['eligible'])
    print('expected hits after shuffling the same routing assignments among eligible rows',
          round(randomized, 3))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('poly', type=argparse.FileType(), help='c61.poly, or - for stdin')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--holdout', action='store_true', help='use two disjoint outer strips in a')
    mode.add_argument('--routing', action='store_true', help='train and evaluate mixed routing')
    args = parser.parse_args()
    n, f, g = read_pair(args.poly)
    ell = 11
    u, v = root_rotation(f, g, ell, 0)
    forced = rotate(f, g, u, v)
    neighbor = rotate(f, g, u, v+ell)
    variants = {'original': f, 'forced': forced, 'neighbor': neighbor}
    print(f'rotation (u,v) = ({u},{v}), neighbor v = {v+ell}')
    for name, coeff in variants.items():
        assert norm(coeff, -g[0], g[1]) % n == 0
        content, factors = fmpz_poly(list(coeff)).factor()
        assert abs(content) == 1 and len(factors) == 1 and factors[0][0].degree() == 4
        lifts = sum(norm(coeff, k*ell, 1) % (ell*ell) == 0 for k in range(ell))
        print(name, 'lifts above 0 mod 11', lifts)
        assert lifts == (ell if name == 'forced' else 0)

    menu = {}
    for r in range(ell):
        coeffs = root_rotation(f, g, ell, r)
        if coeffs is None:
            continue
        h = rotate(f, g, *coeffs)
        assert norm(h, -g[0], g[1]) % n == 0
        assert all(norm(h, r+k*ell, 1) % (ell*ell) == 0 for k in range(ell))
        content, factors = fmpz_poly(list(h)).factor()
        if abs(content) == 1 and len(factors) == 1 and factors[0][0].degree() == 4:
            menu[r] = h
    print('menu size', len(set(menu.values())), 'affine classes', sorted(menu))

    # Exact certificate that the original quartic has no automatically lifting odd root.
    delta = int(fmpz_poly(list(f)).discriminant())
    odd = [3, 5, 7, 24533, 1113812582551, 53566460161128417037, 3302626381587952853657]
    assert -delta == 2**8*prod(odd) and len(set(odd)) == len(odd)
    assert all(fmpz(p).is_prime() for p in odd)
    assert int(fmpz_poly(list(forced)).discriminant()) % (ell*ell) == 0
    # Check the exact smoothness routine, including repeated primes and the unit.
    assert smooth_mask([1, -2**19, 2*3*5*7, 5**10, 2**5*11, 11*13], primorial(7)) == [
        True, True, True, True, False, False]

    if args.routing:
        compare_learned_routing(f, g, menu, ell)
        return
    pr, pa = primorial(78682), primorial(111342)
    small_product = int(primorial(97))
    totals = {name: Counter() for name in variants}
    menu_tally = Counter()
    for first_b in (1, 33):
        counts = Counter()
        for b in range(first_b, first_b+32):
            span = (chain(range(-40960, -8192), range(8192, 40960))
                    if args.holdout else range(-8192, 8192))
            points = [a for a in span if gcd(a, b) == 1]
            counts['primitive'] += len(points)
            rational = smooth_mask([g[1]*a+g[0]*b for a in points], pr)
            candidates = [a for a, ok in zip(points, rational) if ok]
            counts['rational'] += len(candidates)
            counts['rational on line'] += sum(a % ell == 0 for a in candidates)
            successes = {}
            for name, coeff in variants.items():
                norms = [abs(norm(coeff, a, b)) for a in candidates]
                alg = smooth_mask(norms, pa)
                stats = totals[name]
                for value in norms:
                    cofactor = value
                    while cofactor % ell == 0:
                        stats['11 bits'] += log2(ell)
                        cofactor //= ell
                    while (part := gcd(cofactor, small_product)) > 1:
                        cofactor //= part
                    stats['bits'] += log2(value)
                    stats['cofactor bits'] += log2(cofactor)
                    stats['count'] += 1
                hits = [a for a, ok in zip(candidates, alg) if ok]
                successes[name] = set(hits)
                counts[name] += len(hits)
                counts[name+' on line'] += sum(a % ell == 0 for a in hits)
            missed = set(candidates) - successes['original']
            routed = {a for a in missed if a % ell == 0}
            if b % ell:
                inv_b = pow(b, -1, ell)
                batch = [(a, a*inv_b % ell) for a in candidates if a*inv_b % ell in menu]
                counts['menu eligible'] += len(batch)
                counts['primary eligible hits'] += sum(a in successes['original'] for a, _ in batch)
                for root, h in menu.items():
                    mask = smooth_mask([norm(h, a, b) for a, _ in batch], pa)
                    menu_tally[root] += sum(mask)
                    for (a, r), ok in zip(batch, mask):
                        if ok and r == root:
                            counts['menu hits'] += 1
                            counts['menu fresh'] += int(a in missed)
                        if ok and r != root:
                            menu_tally['other assignments'] += 1
            counts['baseline misses'] += len(missed)
            counts['routed misses'] += len(routed)
            for name in ('forced', 'neighbor'):
                counts[name+' fresh'] += len(missed & successes[name])
                counts[name+' routed fresh'] += len(routed & successes[name])
        print(f'b={first_b}..{first_b+31}', dict(counts), flush=True)
    print('fixed field yields on eligible rows', {r: menu_tally[r] for r in menu})
    print('mean yield with a uniformly chosen nonmatching field per row',
          menu_tally['other assignments']/(len(menu)-1))
    for name, stats in totals.items():
        print(name, 'mean log2 norm / bits from 11 / bits left after primes <= 97',
              *(round(stats[k]/stats['count'], 3) for k in ('bits', '11 bits', 'cofactor bits')))


if __name__ == '__main__':
    main()
