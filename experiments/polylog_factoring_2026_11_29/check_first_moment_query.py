"""Check the actual first call, exact count recovery, and both distorted decision gaps."""
from fractions import Fraction
from itertools import combinations
from math import prod
from random import Random

from flint import arb, ctx, fmpz

from first_moment_query import first_query_instance, high_moment_threshold
from riemann_group import odd_classes, unity_classes


class FirstCall(Exception):
    pass


def capture(*args):
    raise FirstCall(*args)


def check(weights, t, extra, rng):
    count = sum(sum(subset) == t for size in range(len(weights)+1)
                for subset in combinations(weights, size))
    pad, center, primes, length, separation = first_query_instance(weights, t, extra, rng)
    n, q, M, k = pad.n, pad.q, pad.modulus, pad.k
    assert prod(primes) == n and all(fmpz(p).is_prime() for p in primes)
    assert len(primes) == len(set(primes))
    a = pad.witness(center)
    try:
        pad.split(capture)
    except FirstCall as call:
        assert call.args == (M, a, k)
    else:
        raise AssertionError("decoder split before its prescribed first call")
    roots = unity_classes(primes)
    padded = unity_classes([*primes, q])
    d = a*pow(n, -1, q) % q
    delta = Fraction(d, q)
    epsilon = Fraction(1, separation*length)
    assert epsilon < delta < 4*epsilon
    kappa = epsilon/8
    for sign in (-1,1):
        assert sum(abs(Fraction(h,n)-Fraction(1,2)-sign*kappa) <= epsilon/(1024*len(roots))
                   for h in roots) == count
    odds = odd_classes(M, 2*a, [*primes, q])
    v = min(min(j,2*M-j) for j in odds)
    assert v == min(abs(M-2*(a*h % M)) for h in padded)
    with ctx.workprec(2*M.bit_length()+128):
        mass = sum((1/(arb(abs(M-2*(a*h % M)))/(2*M)).sin_pi()**2 for h in padded),
                   arb(0))
        shift = arb(kappa.numerator)/kappa.denominator
        padded_scale = sum(2/(arb(d)/q+sign*shift).sin_pi()**2 for sign in (-1,1))
        norm = mass/padded_scale
        original = sum(1/(arb(abs(n-2*h))/(2*n)).sin_pi()**2 for h in roots)
        fixed = original*shift.sin_pi()**2/2
        assert max(abs(norm-count),abs(fixed-count)) < arb(1)/8
        distortion = 1 << extra
        if count:
            assert min(norm,fixed)/distortion > arb(1)/(2*distortion)
        else:
            assert max(norm,fixed)*distortion < arb(1)/(2*distortion)
        # Enclose the whole infinite sum with the closest term and the progression tail.
        lower = -2*k*arb(v).log()/arb(2).log()
        upper = lower+(4*len(padded)).bit_length()
        threshold = high_moment_threshold(M,length,k)
        if count:
            assert lower-M.bit_length() > threshold
        else:
            assert upper+M.bit_length() < threshold
    return M.bit_length(), len(padded), count


def main():
    rng = Random(291129)
    rows = [check(w,t,e,rng) for w,targets,e in (
        ([1,1,1,1],range(5),2), ([2,2,3],range(8),8),
        ([7,12,25],[1,19,25,33,44],16), ([1,1,2,2,3,3],[6],32))
        for t in targets]
    print("first queries, padded sign vectors, max bits:",len(rows),sum(r[1] for r in rows),
          max(r[0] for r in rows))
    print("counts:",[r[2] for r in rows])


if __name__ == "__main__":
    main()
