"""Local measurements of the log magnitude on the half-grid for N=pq."""
from math import comb, gcd, isqrt
from random import Random

import mpmath as mp


def log_chord(modulus, odd_numerator):
    """Log of |1-exp(pi*i*t/modulus)| at a half-grid point t/2."""
    r = odd_numerator % (2*modulus)
    r = min(r, 2*modulus-r)
    return mp.log(2*mp.sinpi(mp.mpf(r)/(2*modulus)))


def difference(j, order, value):
    return mp.fsum((-1)**(order-i)*comb(order, i)*value(2*(j+i)+1)
                   for i in range(order+1))


def factored_log(p, q, odd_numerator):
    return (mp.log(2) + log_chord(p*q, odd_numerator)
            - log_chord(p, odd_numerator) - log_chord(q, odd_numerator))


def high_difference(n, j, bits):
    """Deterministic from N. The second result is an optional certified split."""
    order = bits+3
    radius = 4*order+1
    j %= n
    with mp.workprec(2*bits + 2*n.bit_length()+80):
        for a in range(j-radius, j+order+radius+2):
            divisor = gcd(a, n)
            if 1 < divisor < n:
                value = lambda t: factored_log(divisor, n//divisor, t)
                return difference(j, order, value), divisor
        return difference(j, order, lambda t: -log_chord(n, t)), None


def cosine_factor(r):
    return 1+2*mp.cospi(1/r)


def model_log_ratio(n, factor_sum):
    disc = factor_sum**2-4*n
    large = (factor_sum+mp.sqrt(disc))/2
    small = n/large
    return mp.log(cosine_factor(mp.mpf(n))/(cosine_factor(large)*cosine_factor(small)))


def recover_from_log_ratio(n, reading):
    with mp.workprec(3*n.bit_length()+80):
        # The possible factor sum is in [ceil(2 sqrt(N)), floor(N/3+3)].
        low, high = isqrt(4*n)+1, n//3+3
        while low < high:
            mid = (low+high)//2
            if model_log_ratio(n, mid) < reading:
                low = mid+1
            else:
                high = mid
        for candidate_sum in (low-1, low, low+1):
            disc = candidate_sum**2-4*n
            if disc >= 0:
                root = isqrt(disc)
                if root*root == disc:
                    factor = (candidate_sum-root)//2
                    if factor > 1 and n % factor == 0:
                        return factor
        raise ValueError("reading did not yield a divisor")


def check_high_differences():
    p, q = 1009, 6007
    n = p*q
    rng = Random(2026112804)
    baseline = splits = 0
    for bits in (8, 24, 48, 96):
        with mp.workprec(2*bits + 2*n.bit_length()+90):
            js = [0, p, q, n-1, n//2]+[rng.randrange(n) for _ in range(18)]
            for j in js:
                approx, divisor = high_difference(n, j, bits)
                actual = difference(j, bits+3, lambda t: factored_log(p, q, t))
                assert abs(approx-actual) < mp.mpf(2)**(-bits)
                if divisor is None:
                    baseline += 1
                else:
                    assert divisor in (p, q)
                    splits += 1
    print(f"92 high-difference checks, {baseline} public baselines and {splits} gcd splits")

    p, q = (1<<255)-19, (1<<255)+95
    n = p*q
    for bits, j, should_split in [(32, 0, False), (96, n//7, False), (64, p+2, True)]:
        approx, divisor = high_difference(n, j, bits)
        with mp.workprec(2*bits+2*n.bit_length()+100):
            actual = difference(j, bits+3, lambda t: factored_log(p, q, t))
            assert abs(actual-approx) < mp.mpf(2)**(-bits)
        assert (divisor is not None) == should_split
    print("Three 511-bit native controls: two public baselines and one certified gcd")


def check_single_reading():
    fixtures = [(3, 5), (5, 107), (101, 103), (1009, 6007),
                ((1<<31)-1, (1<<61)-1), ((1<<61)-1, (1<<127)-1),
                ((1<<255)-19, (1<<255)+95), ((1<<127)-1, (1<<521)-1)]
    for p, q in fixtures:
        n = p*q
        with mp.workprec(3*n.bit_length()+100):
            # Factor-assisted reference. The decoder receives only n and the noisy scalar.
            measured = factored_log(p, q, 3)-factored_log(p, q, 1)
            if n < 20000:
                def literal(t):
                    return mp.fsum(log_chord(n, t-2*a) for a in range(n) if gcd(a, n) == 1)
                assert abs(literal(3)-literal(1)-measured) < mp.mpf(2)**(-2*n.bit_length())
            exact = model_log_ratio(n, p+q)
            assert abs(exact-measured) < mp.mpf(2)**(-2*n.bit_length())
            noise = 1/(n*mp.sqrt(n))
            for sign in (-1, 1):
                assert recover_from_log_ratio(n, measured+sign*noise) in (p, q)
        print(f"Fixed second difference at {n.bit_length()} bits: both noise signs verified")


if __name__ == "__main__":
    check_high_differences()
    check_single_reading()
