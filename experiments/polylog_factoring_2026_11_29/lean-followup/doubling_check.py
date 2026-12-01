"""Check the Gaussian Kummer test over small primes and one composite, using integers only."""

from collections import Counter
from math import gcd, isqrt


def primes_up_to(limit):
    return [s for s in range(5, limit + 1) if all(s % d for d in range(2, isqrt(s) + 1))]


def double(u, v, modulus):
    return (u*u - v*v)**2 % modulus, 4*u*v*(u*u + v*v) % modulus


def first_factor(n, x, steps):
    """Use just the public input, one finite seed x and a step budget."""
    u, v = x % n, 1
    for j in range(1, steps + 1):
        u, v = double(u, v, n)
        factor = gcd(u + x*v, n)
        if 1 < factor < n:
            return j, factor
    return None


def frobenius(s):
    """Oriented Frobenius for validation. Conjugating it gives the same counts."""
    squares = {y*y % s for y in range(1, s)}
    trace = 0
    for x in range(s):
        f = (x**3 + x) % s
        if f:
            trace += -1 if f in squares else 1
    assert trace % 2 == 0
    a = trace // 2
    b = isqrt(s - a*a)
    assert a*a + b*b == s
    return a, b


def predicted_count(m, a, b):
    # Count finite abscissae. Each unramified x has the two lifts P and -P.
    return sum(gcd(m*m + 1, a - eps + sign*m*b) - (1 + m%2)
               for eps in (-1, 1) for sign in (-1, 1)) // 2


def multiply_x(m, x, modulus):
    """Montgomery ladder for finite nonbranch seed x with nonzero abscissa."""
    u, v, w, z = 1, 0, x, 1
    for bit in bin(m)[2:]:
        added = ((u*w-v*z)**2 % modulus, x*(u*z-v*w)**2 % modulus)
        if bit == '1':
            u, v, w, z = *added, *double(w, z, modulus)
        else:
            u, v, w, z = *double(u, v, modulus), *added
    return u, v


def composite_index_counts():
    # Validate odd-index correction and composite scalar using the independent ladder.
    for s in primes_up_to(107):
        if s % 4 != 1:
            continue
        for q in (11, 19, 23):
            for m in (s*q, s*q+1, (s*q)**2+1):
                count = 0
                for x in range(s):
                    if (x**3+x) % s:
                        u, v = multiply_x(m, x, s)
                        assert (u, v) != (0, 0)
                        count += (u + x*v) % s == 0
                assert count == predicted_count(m, *gaussian_representation(s))
    for scale in (1000, 10000, 100000, 1000000):
        buckets = {1: [], 3: []}
        for s in range(scale + 1, 2*scale, 2):
            if all(s % d for d in range(3, isqrt(s)+1, 2)) and len(buckets[s%4]) < 16:
                buckets[s%4].append(s)
            if all(len(v)==16 for v in buckets.values()):
                break
        hits = seeds = 0
        for s in buckets[1]:
            a, b = gaussian_representation(s)
            for q in buckets[3]:
                hits += predicted_count(s*q, a, b)
                seeds += s - 3  # finite seeds except the three rational 2-torsion abscissae
        print("scale, N-index split-side successes/eligible seeds:", scale, hits, seeds)


def first_hit_counts(counts):
    # A seed first detected at d reappears exactly at odd multiples of d.
    first = counts.copy()
    for d in range(1, len(first)):
        assert first[d] >= 0
        for j in range(3*d, len(first), 2*d):
            first[j] -= first[d]
    return first


def gaussian_representation(s):
    # Changing the signs of a,b preserves the four-term sum. The real part
    # of Frobenius is odd since all four points of order dividing 2 are rational.
    for a in range(1, isqrt(s)+1, 2):
        b = isqrt(s - a*a)
        if a*a + b*b == s:
            return a, b
    raise ValueError("expected a prime congruent to 1 modulo 4")


def larger_counts(sample_size=64):
    for threshold in (1000, 10000, 100000, 1000000):
        seeds = hits = primes = easy = 0
        for s in range(threshold + 1, 2*threshold, 4):
            if not all(s % d for d in range(3, isqrt(s)+1, 2)):
                continue
            a, b = gaussian_representation(s)
            steps = s.bit_length()**2
            counts = [0] + [predicted_count(1 << j, a, b) for j in range(1, steps+1)]
            hit = sum(first_hit_counts(counts))
            assert hit <= s
            hits += hit
            easy += hit > 0
            seeds += s
            primes += 1
            if primes == sample_size:
                break
        print("scale, primes, primes with hits, successful and total seeds:",
              threshold, primes, easy, hits, seeds)


def slope_tie_example():
    n, x, slope = 209, 5, 1
    for _ in range(2):
        u = (x*x - 1)**2
        v = 4*(x**3 + x)
        inverse = pow(v, -1, n)
        slope = slope*(4*x*(x*x - 1)*v - u*(12*x*x + 4))*inverse**2 % n
        x = u*inverse % n
    assert (x, slope) == (5, 15) and gcd(slope - 4, n) == 11
    print("projective collision at N=209, x=5, j=2: endpoint=5, slope=15, gcd(15-4,209)=11")


def audit(limit=997, steps=12):
    stats = {key: Counter() for key in ('split', 'inert')}
    hits_at_step = Counter()
    for s in primes_up_to(limit):
        kind = 'split' if s % 4 == 1 else 'inert'
        count = [0] * (steps + 1)
        any_hit = 0
        for x in range(s):
            u, v = x, 1
            hit = False
            for j in range(1, steps + 1):
                u, v = double(u, v, s)
                if (u + x*v) % s == 0:
                    assert v and (x**3 + x) % s
                    count[j] += 1
                    hit = True
            any_hit += hit
        assert sum(first_hit_counts(count)) == any_hit
        pi = frobenius(s) if kind == 'split' else None
        if pi:
            assert tuple(map(abs, pi)) == gaussian_representation(s)
        for j in range(1, steps + 1):
            expected = predicted_count(1 << j, *pi) if pi else 0
            assert count[j] == expected, (s, j, count[j], expected)
            hits_at_step[kind, j] += count[j]
        stats[kind].update(primes=1, seeds=s, hit_seeds=any_hit, hit_primes=int(any_hit > 0))
    for kind, values in stats.items():
        print(kind, dict(values))
        print("successful seeds at j=1,4,8,12:", [hits_at_step[kind,j] for j in (1,4,8,12)])


if __name__ == '__main__':
    audit()
    larger_counts()
    composite_index_counts()
    assert first_factor(272483, 2, 2) == (2, 521)
    slope_tie_example()
