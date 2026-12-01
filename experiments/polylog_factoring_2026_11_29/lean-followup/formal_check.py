"""Check formal Frobenius support, and the one-binomial semiprime reduction."""
from collections import Counter
from itertools import combinations
from math import comb, gcd, isqrt


def primes_through(limit):
    return [k for k in range(2, limit + 1) if all(k % j for j in range(2, isqrt(k) + 1))]


def lucas(n, k, prime):
    result = 1
    while k:
        n, a = divmod(n, prime)
        k, b = divmod(k, prime)
        if a < b:
            return 0
        result = result * comb(a, b) % prime
    return result


def root_floor(value, exponent):
    lo, hi = 0, 1 << ((value.bit_length() + exponent - 1) // exponent)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid**exponent <= value:
            lo = mid
        else:
            hi = mid - 1
    return lo


def support_factor(modulus, k, width):
    """Probe X^k of S^b, for b <= width. k is already shifted by the public monomial."""
    for h in range(1, k.bit_length()):
        for leading in range(1, width + 1):
            top = root_floor(k // leading, h)
            for candidate in range(max(2, top - width), top + 1):
                g = gcd(candidate, modulus)
                if 1 < g < modulus:
                    return g
    return None


def local_reciprocal(prime, height, n):
    powers = []
    power = 1
    while power <= n:
        powers.append(power)
        power *= prime**height
    reciprocal = [1]
    for i in range(1, n + 1):
        reciprocal.append(sum(reciprocal[i-j] for j in powers if j <= i) % prime)
    return reciprocal


def digit_formula(prime, height, n):
    m = n + 1
    groups = [[] for _ in range(height)]
    pos = 0
    while m:
        m, digit = divmod(m, prime)
        groups[pos % height].append(digit)
        pos += 1
    result = 1
    for group in groups:
        total = 0
        for digit in group:
            total += digit
            if total >= prime:
                return 0
            result = result * comb(total, digit) % prime
    return result


def public_reciprocal(degree, limit):
    # Y = X + Y^degree has Fuss-Catalan coefficient at exponent 1 + (degree-1)j.
    terms = []
    for j in range((limit - 1) // (degree - 1) + 1):
        k = 1 + (degree - 1) * j
        terms.append((k, (comb(degree*j, j) // k) % degree))
    reciprocal = [1]
    for k in range(1, limit + 1):
        reciprocal.append(sum(c*reciprocal[k-e] for e, c in terms if e <= k) % degree)
    return reciprocal


def check():
    probes = 0
    for s in primes_through(11):
        for e in (1, 2):
            x = local_reciprocal(s, e, 400)
            for n, actual in enumerate(x):
                assert actual == digit_formula(s, e, n)
                probes += 1
    print("local reciprocal coefficients:", probes)

    supports = 0
    for p, q in combinations(primes_through(19), 2):
        for s in (p, q):
            for e in (1, 2):
                for a in range(1, 4):
                    for b in range(3):
                        for c in range(2):
                            k = a*s**(2*e) + b*s**e + c
                            assert support_factor(p*q, k, a+b+c) in (p, q)
                            supports += 1
    print("support indices with nonconstant prime powers:", supports)

    direct = 0
    for N in (6, 10, 15, 21, 35, 55):
        limit = N*N-1
        seq = public_reciprocal(N, limit)
        for n, observed in enumerate(seq):
            k = n // (N-1)
            assert observed == comb(n+k+1, k) % N
            direct += 1
        assert seq[limit] == comb(N*N+N, N) % N
    print("public algebraic reciprocal coefficients:", direct)

    balanced = 0
    for p, q in combinations(primes_through(67), 2):
        if q >= 2*p:
            continue
        N = p*q
        observed = comb(N*(N+1), N) % N
        assert observed == (1+q*q) % N and gcd(observed-1, N) == q
        balanced += 1
    print("balanced semiprimes, full integer binomial:", balanced)
    unbalanced = 0
    for p,q in ((3,11),(3,29),(5,41),(7,19)):
        N = p*q
        for t in range(N):
            top = (1+t*N)*N
            observed = comb(top,N)
            assert observed % q == 1 and observed % p == lucas(top,N,p)
            unbalanced += 1
    print("unbalanced public integer binomial checks:", unbalanced)

    periods = trials = failures_at_one = 0
    first = None
    for p, q in combinations(primes_through(127), 2):
        N = p*q
        period = 1
        while p*period <= q:
            period *= p
        values = []
        for t in range(period):
            top = (1+t*N)*N
            assert lucas(top, N, q) == 1
            values.append(lucas(top, N, p))
        assert 2*Counter(values)[1] <= period
        if values[1] == 1:
            failures_at_one += 1
            if first is None:
                first = (p, q)
        if p % 2:
            full, tail = divmod(N,period)
            hits = full * (period-values.count(1)) + sum(v != 1 for v in values[:tail])
            assert 2*hits > N
        periods += 1
        trials += period
    print("complete periods, residues, failures of fixed t=1, first:", periods, trials, failures_at_one, first)


if __name__ == '__main__':
    check()
