"""Exact checks for the central binomial window and the two-point weighted filter."""

from math import comb, gcd, isqrt


def first_fermat_factor(n):
    a = isqrt(n) + 1
    delta = a * a - n
    b = isqrt(delta)
    return a - b if b * b == delta else None


def binomial_row(n):
    row = [1]
    for k in range(n):
        row.append(row[-1] * (n - k) // (k + 1))
    return row


def two_point_fold(n, b, twist):
    """Coefficient of x^(b mod 2) in (1+x)^(2b) modulo n and x^2-twist."""
    def multiply(u, v):
        return ((u[0] * v[0] + twist * u[1] * v[1]) % n,
                (u[0] * v[1] + u[1] * v[0]) % n)

    value = (1, 0)
    power = (1, 1)
    exponent = 2 * b
    while exponent:
        if exponent & 1:
            value = multiply(value, power)
        power = multiply(power, power)
        exponent >>= 1
    return value[b % 2]


def predicted_local_roots(prime, b):
    count = 0
    for order in (prime - 1, prime + 1):
        g = gcd(2 * b, order)
        if b % 2:
            count += g - 2
        elif (order // g) % 2 == 0:
            count += g
    return count // 2


def evaluate(coefficients, t, n):
    value = 0
    for c in reversed(coefficients):
        value = (value * t + c) % n
    return value


def check():
    primes = [p for p in range(3, 240, 2) if all(p % d for d in range(3, isqrt(p) + 1, 2))]
    cases = fermat = outside_fermat = window_entries = 0
    local_cases = set()
    for p in primes:
        if p >= 120:
            break
        for q in primes:
            if not p < q < 2 * p:
                continue
            n = p * q
            b = isqrt(n)
            w = isqrt(b)
            row = binomial_row(2 * b)
            band = row[p:2 * b - p + 1]
            assert all(gcd(c, n) == q for c in band)
            assert gcd(row[p - 1], n) == gcd(row[2 * b - p + 1], n) == n
            assert all(gcd((2 * b - k) * (k + 1), n) == 1 for k in range(p, 2 * b - p))
            window_entries += len(band)
            first = first_fermat_factor(n)
            if first is None:
                assert b - p >= w
                coeffs = row[b - w:b + w + 1]
                residues = [gcd(evaluate(coeffs, t, n), n) for t in range(p)]
                assert set(residues) <= {q, n} and residues.count(n) <= 2 * w
                outside_fermat += 1
            else:
                assert first == p
                fermat += 1
            # Check the ring implementation against direct weighted coefficient sums.
            for twist in (-2, 0, 1, 3, 17):
                assert two_point_fold(n, b, twist) == evaluate(row[b % 2::2], twist, n)
            local_cases.update(((p, b), (q, b)))
            cases += 1
    twists = 0
    for prime, b in sorted(local_cases):
        count = sum(two_point_fold(prime, b, t) == 0 for t in range(1, prime))
        assert count == predicted_local_roots(prime, b)
        twists += prime - 1
    n = 503 * 937
    b = isqrt(n)
    w = isqrt(b)
    assert first_fermat_factor(n) is None
    assert all(gcd(comb(2 * b, k), n) == 937 for k in range(b - w, b + w + 1))
    print(f"{cases} balanced pairs, {fermat} first Fermat splits, {outside_fermat} remaining")
    print(f"{window_entries} full-band entries, {len(local_cases)} local root counts, {twists} unit twists")
    print(f"N={n}, B={b}, public window [{b-w}, {b+w}], all gcds 937")


if __name__ == "__main__":
    check()
