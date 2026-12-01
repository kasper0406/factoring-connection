"""Direct checks and reproducible covered/uncovered cohorts for the gap-factor search."""

from collections import Counter
from itertools import combinations
from math import prod
from random import Random

from variable_modulus_sum import (
    Work, balanced_search, complement_bases, floor_root, gap_factor, plan_runs,
    prime_band, square_roots_lifted, weighted_search,
)


def bands(n):
    first = floor_root(n-1, 6)+1
    return [(first, 2*first), (floor_root(n**2-1, 15)+1, floor_root(n**11, 60))]


def test_roots_and_alignment():
    draw = Random(19).randrange
    for ell in prime_band(3, 37):
        h = ell*ell
        for v in range(1, 2*ell):
            if v % ell:
                roots = {r for r in range(h) if (r*r-v) % h == 0}
                assert roots == set(square_roots_lifted(v, ell, draw))
    plan = [(ell, []) for ell in prime_band(3, 59)]
    n = 1009*1013
    for size in range(1, len(plan)+1):
        selected = plan[:size]
        h = prod(ell*ell for ell, _ in selected)
        work = Work()
        for base, (ell, _) in complement_bases(2, selected, 0, size, n, work):
            assert base == pow(2, h//(ell*ell), n)
            assert pow(base, ell*ell, n) == pow(2, h, n)
        assert work.alignment_powers <= size*(size-1).bit_length()


def check_pair(p, q, bounds, draw):
    n = p*q
    low, high = bounds
    witness = {ell for ell in prime_band(low, high) if (p-q) % ell == 0}
    direct, plan = plan_runs(n, low, high, draw, Work())
    assert direct is None  # these cohorts have prime factors exceeding the band
    located = {ell for ell, runs in plan for first, count in runs
               if (p+q-first) % (ell*ell) == 0 and 0 <= (p+q-first)//(ell*ell) < count}
    assert witness == located
    d, w = gap_factor(n, low, high, draw)
    assert d is None or d in (p, q)
    assert not witness or d is not None
    if w.cause == 'square witness':
        assert w.witness in witness
    return bool(witness), w.cause, d


def witness_weights(p, q, moduli, limit):
    """Independent oracle from both orientations, using the known primes."""
    result = set()
    for ell in moduli:
        for a, b in ((p, q), (q, p)):
            residue = a * pow(b, -1, ell) % ell
            result.update(range(residue, limit+1, ell))
    return result


def test_weighted():
    draw = Random(819).randrange
    count = 0
    for p, q in combinations(prime_band(101, 157), 2):
        moduli = prime_band(7, 19)
        weights = witness_weights(p, q, moduli, 6)
        for t in range(1, 7):
            _, plan = plan_runs(p*q, 7, 19, draw, Work(), t)
            located = any((s-first) % (ell*ell) == 0
                          and 0 <= (s-first)//(ell*ell) < length
                          for ell, runs in plan for first, length in runs
                          for s in (p+t*q, q+t*p))
            assert located == (t in weights)
            d, _ = gap_factor(p*q, 7, 19, draw, weight=t)
            assert d is None or d in (p, q)
            assert not located or d is not None
            count += 1
    print('weighted pair/range checks', count)

    primes = prime_band(2**19, 2**20)
    inputs = Random(20261129)
    hits, splits = Counter(), Counter()
    for _ in range(512):
        p, q = inputs.sample(primes, 2)
        bounds = bands(p*q)[0]
        weights = witness_weights(p, q, prime_band(*bounds), 16)
        d, ledger = weighted_search(p*q, *bounds, 16, draw)
        assert (not weights or d is not None) and d in (None, p, q)
        for cap in (1, 2, 4, 8, 16):
            hits[cap] += bool(weights and min(weights) <= cap)
            splits[cap] += bool(d and len(ledger) <= cap)
    print('512 pairs, cap: guaranteed-by-witness, actual splits')
    for cap in hits:
        print(cap, hits[cap], splits[cap])


def main():
    test_roots_and_alignment()
    rng = Random(101)
    cases = 0
    for p, q in combinations(prime_band(101, 199), 2):
        for bounds in [(3, 13), (17, 31), (37, 43)]:
            check_pair(p, q, bounds, rng.randrange)
            cases += 1
    print('exhaustive pair/band checks', cases)
    # Select two distinct primes uniformly without replacement from [X, 2X].
    primes = prime_band(2**19, 2**20)
    inputs, bases = Random(20261129), Random(88)
    counts = [Counter(), Counter()]
    for _ in range(512):
        p, q = inputs.sample(primes, 2)
        for i, bounds in enumerate(bands(p*q)):
            hit, cause, d = check_pair(p, q, bounds, bases.randrange)
            counts[i]['covered' if hit else 'uncovered'] += 1
            counts[i]['incidental' if d and not hit else cause] += 1
    print('512 distinct-prime pairs sampled with replacement between pairs')
    for name, tally in zip(('dyadic', 'wide'), counts):
        print(name, dict(tally))

    p, q = 17592186044423, 26388279111349
    bounds = bands(p*q)[0]
    d, work = gap_factor(p*q, *bounds, Random(0).randrange)
    assert d == p and work.cause == 'square witness' and work.witness == 36007
    print('89-bit planted case', p*q, bounds, work)
    p, q = 687195162223, 549755813911
    factor, ledger = weighted_search(p*q, *bands(p*q)[0], 3, Random(9).randrange)
    assert factor in (p, q) and [w.cause for w in ledger] == [
        'inconclusive', 'inconclusive', 'polynomial gcd']
    print('79-bit weighted case', p*q, [(w.cause, w.width, w.giants) for w in ledger])
    test_weighted()

    # Force the order-one base on the first base trial; ell=3 needs no random root.
    n = 1009*1051
    draws = iter([0, 1])
    d, work = gap_factor(n, 3, 3, lambda k: next(draws))
    assert d in (1009, 1051) and work.trials == 2
    assert gap_factor(n, 2, 2)[0] is None
    assert gap_factor(n, 1009, 1009)[0] == 1009
    assert balanced_search(n, Random(17).randrange)[0] in (1009, 1051)


if __name__ == '__main__':
    main()
