"""Check the falling-factorial jet attached to the unscaled half-window."""

from math import gcd, isqrt


def factorization(n):
    factors = {}
    divisor = 3
    while divisor * divisor <= n:
        while n % divisor == 0:
            factors[divisor] = factors.get(divisor, 0) + 1
            n //= divisor
        divisor += 2
    if n > 1:
        factors[n] = factors.get(n, 0) + 1
    return factors


def interval_jets(n, start, evaluation, degree):
    """Return Hasse derivatives through degree at an integer evaluation."""
    half = (n - 1) // 2
    coefficients = [1] + [0] * degree
    for value in range(start + 1, start + half + 1):
        constant = (evaluation - value) % n
        updated = [0] * (degree + 1)
        for index, coefficient in enumerate(coefficients):
            updated[index] = (updated[index] + constant * coefficient) % n
            if index < degree:
                updated[index + 1] = (updated[index + 1] + coefficient) % n
        coefficients = updated
    return coefficients


def first_kind_row(n, degree):
    """Coefficients of T(T-1)...(T-M+1) modulo n, M=(n-1)/2."""
    half = (n - 1) // 2
    coefficients = [1] + [0] * degree
    current_degree = 0
    for shift in range(half):
        upper = min(current_degree + 1, degree)
        for index in range(upper, -1, -1):
            value = -shift * coefficients[index]
            if index:
                value += coefficients[index - 1]
            coefficients[index] = value % n
        current_degree = upper
    return coefficients


def radical(n):
    result = 1
    for prime in factorization(n):
        result *= prime
    return result


def prefix_content(n, coefficients, degree):
    answer = n
    for coefficient in coefficients[: degree + 1]:
        answer = gcd(answer, coefficient)
    return answer


def first_split_from_row(n):
    primes = sorted(factorization(n))
    if len(primes) < 2:
        return None
    largest = primes[-1]
    guaranteed_degree = (n // largest + 1) // 2
    coefficients = first_kind_row(n, guaranteed_degree)
    for degree, coefficient in enumerate(coefficients):
        divisor = gcd(coefficient, n)
        if 1 < divisor < n:
            return degree, divisor, guaranteed_degree
    raise AssertionError("the guaranteed Hasse coefficient did not split")


def mixed_roots(n):
    return [
        value
        for value in range(2, n - 1)
        if (value * value - 1) % n == 0
    ]


def check_small_inputs(limit=501):
    composites = splits = prefix_checks = repeated = 0
    maximum_ratio = 0.0
    for n in range(9, limit + 1, 2):
        factors = factorization(n)
        if len(factors) < 2:
            continue
        composites += 1
        if any(exponent > 1 for exponent in factors.values()):
            repeated += 1
        largest = max(factors)
        guaranteed_degree = (n // largest + 1) // 2
        coefficients = first_kind_row(n, guaranteed_degree)

        degree, divisor, bound = first_split_from_row(n)
        assert degree <= bound
        assert 1 < divisor < n and n % divisor == 0
        splits += 1
        maximum_ratio = max(maximum_ratio, degree / isqrt(n))

        # The radical of the prefix content contains exactly the primes whose
        # forced zero multiplicity is still larger than the prefix degree.
        half = (n - 1) // 2
        for prefix in range(1, guaranteed_degree + 1):
            content = prefix_content(n, coefficients, prefix)
            observed = gcd(radical(n), content)
            expected = 1
            for prime in factors:
                if prefix < (n // prime + 1) // 2:
                    expected *= prime
            assert observed == expected

            cutoff = (half - 1) // prefix
            trial_radical = 1
            for prime in factors:
                if prime <= cutoff:
                    trial_radical *= prime
            assert observed == trial_radical
            prefix_checks += 1
    return composites, splits, repeated, prefix_checks, maximum_ratio


def check_opposite_windows():
    n = 11_009
    roots = mixed_roots(n)
    assert roots == [2_726, 8_283]
    half = (n - 1) // 2
    starts = (2_725, 2_726)
    parities = [sum(start < root <= start + half for root in roots) % 2 for start in starts]
    assert parities == [1, 0]

    universal_degree = 49
    for start in starts:
        for evaluation in (-1, 1):
            coefficients = interval_jets(n, start, evaluation, universal_degree)
            assert all(coefficient == 0 for coefficient in coefficients)

    coefficients = first_kind_row(n, 51)
    assert all(coefficient == 0 for coefficient in coefficients[:51])
    assert gcd(coefficients[51], n) == 101
    return {
        "N": n,
        "starts": starts,
        "window_parities": parities,
        "common_zero_jet_through": universal_degree,
        "first_kind_split_degree": 51,
        "divisor": 101,
    }


if __name__ == "__main__":
    composites, splits, repeated, prefix_checks, maximum_ratio = check_small_inputs()
    print(
        {
            "odd_composites_with_multiple_primes": composites,
            "verified_splits": splits,
            "repeated_factor_inputs": repeated,
            "prefix_content_checks": prefix_checks,
            "maximum_first_split_degree_over_sqrt_N": round(maximum_ratio, 3),
            "opposite_window_control": check_opposite_windows(),
        }
    )
