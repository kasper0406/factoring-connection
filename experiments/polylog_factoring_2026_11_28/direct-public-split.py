"""Test derivative-enriched cyclic folds of a central binomial coefficient.

The public evaluator works in
  (Z/NZ)[x,y] / (x^d-(1+y), y^(R+1))
and obtains all centered quotient moments through degree R by repeated squaring.
"""

from math import comb, gcd, isqrt


def multiply(left, right, modulus, width, degree):
    out = [[0] * (degree + 1) for _ in range(width)]
    for a in range(width):
        for b in range(width):
            target = a + b
            wrap = target >= width
            if wrap:
                target -= width
            for j, value_a in enumerate(left[a]):
                if not value_a:
                    continue
                for k, value_b in enumerate(right[b][: degree + 1 - j]):
                    if not value_b:
                        continue
                    value = value_a * value_b
                    out[target][j + k] = (out[target][j + k] + value) % modulus
                    if wrap and j + k < degree:
                        out[target][j + k + 1] = (
                            out[target][j + k + 1] + value
                        ) % modulus
    return out


def quotient_taylor(modulus, exponent, width, degree):
    """Coefficient table of (1+x)^exponent in the truncated quotient."""
    one = [[0] * (degree + 1) for _ in range(width)]
    one[0][0] = 1
    base = [[0] * (degree + 1) for _ in range(width)]
    base[0][0] = 1
    if width == 1:
        base[0][0] += 1
        if degree:
            base[0][1] = 1
    else:
        base[1][0] = 1
    answer = one
    while exponent:
        if exponent & 1:
            answer = multiply(answer, base, modulus, width, degree)
        exponent >>= 1
        if exponent:
            base = multiply(base, base, modulus, width, degree)
    return answer


def finite_difference(power, shift, order):
    """Delta^order of (k-shift)^power at k=0."""
    return sum(
        (-1) ** (order - value) * comb(order, value) * (value - shift) ** power
        for value in range(order + 1)
    )


def public_moments(modulus, width, degree):
    """Return M_r=sum_{i=B mod d}(k-floor(B/d))^r C(2B,i) mod N."""
    cutoff = isqrt(modulus)
    residue = cutoff % width
    shift = cutoff // width
    table = quotient_taylor(modulus, 2 * cutoff, width, degree)
    taylor = table[residue]
    return [
        sum(
            finite_difference(power, shift, order) * taylor[order]
            for order in range(power + 1)
        )
        % modulus
        for power in range(degree + 1)
    ]


def direct_moments(modulus, width, degree, coefficients=None):
    cutoff = isqrt(modulus)
    residue = cutoff % width
    shift = cutoff // width
    if coefficients is None:
        coefficients = [
            comb(2 * cutoff, index) % modulus for index in range(2 * cutoff + 1)
        ]
    return [
        sum(
            pow((index - residue) // width - shift, power, modulus)
            * coefficients[index]
            for index in range(residue, 2 * cutoff + 1, width)
        )
        % modulus
        for power in range(degree + 1)
    ]


def primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[:2] = b"\x00\x00"
    for value in range(2, isqrt(limit) + 1):
        if sieve[value]:
            sieve[value * value : limit + 1 : value] = b"\x00" * (
                (limit - value * value) // value + 1
            )
    return [value for value in range(2, limit + 1) if sieve[value]]


def sketch_divisors(modulus, max_width, degree):
    found = []
    cutoff = isqrt(modulus)
    coefficients = [
        comb(2 * cutoff, index) % modulus for index in range(2 * cutoff + 1)
    ]
    for width in range(1, max_width + 1):
        for power, value in enumerate(
            direct_moments(modulus, width, degree, coefficients)
        ):
            divisor = gcd(value, modulus)
            if 1 < divisor < modulus:
                found.append((width, power, divisor))
    return found


def check():
    # Independent exact expansion against the public repeated-squaring algebra.
    algebra_checks = 0
    for modulus in (45, 105, 175, 221, 10403):
        for width in range(1, 9):
            got = public_moments(modulus, width, 4)
            expected = direct_moments(modulus, width, 4)
            assert got == expected
            algebra_checks += 1

    # The two published unweighted collision inputs remain collisions after
    # every centered moment through degree eight and every width through 128.
    collision_records = []
    for smaller, larger in ((503, 937), (1009, 1877)):
        modulus = smaller * larger
        split = sketch_divisors(modulus, 128, 8)
        assert not split
        cutoff = isqrt(modulus)
        exact = gcd(comb(2 * cutoff, cutoff), modulus)
        assert exact == larger
        coefficients = [
            comb(2 * cutoff, index) % modulus for index in range(2 * cutoff + 1)
        ]
        for width in (1, 2, 3, 5, 16, 31):
            assert public_moments(modulus, width, 8) == direct_moments(
                modulus, width, 8, coefficients
            )
            algebra_checks += 1
        # Odd moments cancel exactly over Z by i <-> 2B-i symmetry.
        for width in range(1, 129):
            moments = direct_moments(modulus, width, 8, coefficients)
            assert all(moments[power] == 0 for power in (1, 3, 5, 7))
        collision_records.append(
            {
                "N": modulus,
                "B": cutoff,
                "tested_sketches": 128 * 9,
                "exact_divisor": exact,
            }
        )

    # Measure this fixed public family on fresh balanced semiprimes.
    ps = [prime for prime in primes(500) if prime >= 53]
    balanced = []
    for index, smaller in enumerate(ps):
        for larger in ps[index + 1 :]:
            if larger >= 2 * smaller:
                break
            balanced.append((smaller, larger))
    balanced = balanced[:: max(1, len(balanced) // 80)][:80]
    balanced_hits = 0
    exact_hits = 0
    for smaller, larger in balanced:
        modulus = smaller * larger
        found = sketch_divisors(modulus, 16, 4)
        balanced_hits += bool(found)
        cutoff = isqrt(modulus)
        exact_hits += gcd(comb(2 * cutoff, cutoff), modulus) == larger
    assert exact_hits == len(balanced)

    # General odd composites are outside the balanced-binomial theorem.
    general = (45, 63, 75, 105, 135, 175, 225, 315, 525, 1575, 3465)
    general_hits = sum(bool(sketch_divisors(modulus, 16, 4)) for modulus in general)

    return {
        "algebra_checks": algebra_checks,
        "collision_records": collision_records,
        "balanced_samples": len(balanced),
        "balanced_sketch_hits": balanced_hits,
        "balanced_exact_hits": exact_hits,
        "general_samples": len(general),
        "general_sketch_hits": general_hits,
    }


if __name__ == "__main__":
    print(check())
