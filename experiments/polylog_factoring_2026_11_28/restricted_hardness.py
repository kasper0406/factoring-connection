"""Check structural restrictions in unscaled and doubling-only root windows."""

from itertools import product
from math import gcd, prod
from random import Random


def odd_primes():
    candidate = 3
    while True:
        if all(candidate % divisor for divisor in range(3, int(candidate**0.5) + 1, 2)):
            yield candidate
        candidate += 2


def affine_instance(weights):
    """Return the deterministic prime-power instance used by affine hardness."""
    count = len(weights)
    denominator = 4 * sum(weights) + 4
    moduli = []
    stream = odd_primes()
    for _ in weights:
        prime = next(stream)
        modulus = prime
        while modulus <= 8 * count * denominator:
            modulus *= prime
        moduli.append(modulus)

    modulus = prod(moduli)
    numerators = []
    for weight, local_modulus in zip(weights, moduli, strict=True):
        numerator = (2 * local_modulus * weight + denominator) // (2 * denominator)
        prime = next(
            divisor
            for divisor in range(3, local_modulus + 1, 2)
            if local_modulus % divisor == 0
        )
        if numerator % prime == 0:
            numerator += 1
        numerators.append(numerator)
    terms = [
        (modulus // local_modulus) * numerator
        for local_modulus, numerator in zip(moduli, numerators, strict=True)
    ]
    scale = sum(terms) % modulus
    assert gcd(scale, modulus) == 1
    return denominator, moduli, modulus, numerators, terms, scale


def canonical_terms(moduli):
    modulus = prod(moduli)
    terms = []
    for local_modulus in moduli:
        cofactor = modulus // local_modulus
        terms.append(cofactor * pow(cofactor, -1, local_modulus))
    assert sum(terms) % modulus == 1
    return terms


def multiplicative_order_two(modulus):
    value = 2 % modulus
    order = 1
    while value != 1:
        value = 2 * value % modulus
        order += 1
        assert order <= modulus
    return order


def discrete_log_two(value, modulus):
    current = 1
    order = multiplicative_order_two(modulus)
    for exponent in range(order):
        if current == value % modulus:
            return exponent, order
        current = 2 * current % modulus
    return None


def merge_congruences(a, m, b, n):
    common = gcd(m, n)
    if (b - a) % common:
        return None
    reduced_m = m // common
    reduced_n = n // common
    step = ((b - a) // common) * pow(reduced_m, -1, reduced_n) % reduced_n
    period = m * reduced_n
    return (a + m * step) % period, period


def doubling_exponent(scale, moduli):
    """Return j with 2**j == scale modulo every component, when it exists."""
    exponent, period = 0, 1
    local_data = []
    for local_modulus in moduli:
        local = discrete_log_two(scale, local_modulus)
        if local is None:
            return None, local_data
        local_exponent, local_period = local
        local_data.append(local)
        merged = merge_congruences(
            exponent, period, local_exponent, local_period
        )
        if merged is None:
            return None, local_data
        exponent, period = merged
    return (exponent, period), local_data


def crt(residues, moduli):
    modulus = prod(moduli)
    return sum(
        residue
        * (modulus // local_modulus)
        * pow(modulus // local_modulus, -1, local_modulus)
        for residue, local_modulus in zip(residues, moduli, strict=True)
    ) % modulus


def is_prime_64(value):
    if value < 2:
        return False
    for prime in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if value % prime == 0:
            return value == prime
    odd_part = value - 1
    power = 0
    while odd_part % 2 == 0:
        power += 1
        odd_part //= 2
    for base in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if base % value == 0:
            continue
        witness = pow(base, odd_part, value)
        if witness in (1, value - 1):
            continue
        for _ in range(power - 1):
            witness = witness * witness % value
            if witness == value - 1:
                break
        else:
            return False
    return True


def prime_completion(weights):
    """Realise desired local weights, while exposing the extra CRT sign."""
    denominator, moduli, base, numerators, _, _ = affine_instance(weights)
    residues = [
        pow((base // local_modulus) * numerator, -1, local_modulus)
        for local_modulus, numerator in zip(moduli, numerators, strict=True)
    ]
    progression = crt(residues, moduli)
    multiplier = 0
    while True:
        completion = progression + multiplier * base
        assert completion < 1 << 64
        if is_prime_64(completion):
            break
        multiplier += 1
        assert multiplier < 20_000

    modulus = base * completion
    extra_numerator = pow(base, -1, completion)
    terms = [
        (modulus // local_modulus) * numerator
        for local_modulus, numerator in zip(moduli, numerators, strict=True)
    ]
    terms.append(base * extra_numerator)

    # Verify that the requested numerators really are the canonical ones.
    all_moduli = moduli + [completion]
    assert terms == canonical_terms(all_moduli)
    return denominator, modulus, completion, extra_numerator, terms


def cyclic_interval(value, end, length, modulus):
    return (value - (end - length + 1)) % modulus < length


def naive_completed_count(weights, target):
    """Try to isolate the positive completion-prime sign by translating the window."""
    denominator, modulus, completion, extra_numerator, terms = prime_completion(weights)
    signed_target = 2 * target - sum(weights)
    # The extra CRT component translates the intended cluster by a/P.
    numerator = extra_numerator * modulus // completion
    end = (numerator + modulus * (signed_target + 1) // denominator) % modulus
    length = (modulus - 1) // 2
    got = sum(
        cyclic_interval(
            sum(sign * term for sign, term in zip(signs, terms, strict=True))
            % modulus,
            end,
            length,
            modulus,
        )
        for signs in product((-1, 1), repeat=len(terms))
    )
    expected = sum(
        sum(weight for bit, weight in zip(bits, weights, strict=True) if bit)
        <= target
        for bits in product((0, 1), repeat=len(weights))
    )
    return got, expected, modulus.bit_length()


def check():
    rng = Random(28012026)
    affine_checks = 0
    doubling_trials = 0
    doubling_hits = 0
    doubling_by_components = {}
    maximum_bits = 0

    for count in range(1, 6):
        component_hits = 0
        for _ in range(80):
            weights = [rng.randrange(1, 20) for _ in range(count)]
            _, moduli, modulus, _, affine_terms, scale = affine_instance(weights)
            unscaled_terms = canonical_terms(moduli)
            assert all(term * term % modulus == term % modulus for term in unscaled_terms)
            assert all(
                affine_term % modulus == scale * term % modulus
                for affine_term, term in zip(affine_terms, unscaled_terms, strict=True)
            )
            solution, _ = doubling_exponent(scale, moduli)
            if solution is not None:
                exponent, _ = solution
                assert pow(2, exponent, modulus) == scale
                doubling_hits += 1
                component_hits += 1
            doubling_trials += 1
            affine_checks += 1
            maximum_bits = max(maximum_bits, modulus.bit_length())
        doubling_by_components[count] = component_hits

    completion_examples = []
    for weights in ([1], [1, 2], [2, 3], [1, 2, 4], [2, 5, 7]):
        mismatch = None
        for target in range(sum(weights) + 1):
            got, expected, bits = naive_completed_count(weights, target)
            maximum_bits = max(maximum_bits, bits)
            if got != expected:
                mismatch = (target, got, expected)
                break
        assert mismatch is not None
        completion_examples.append((weights, mismatch))

    return {
        "canonical_affine_identities": affine_checks,
        "doubling_orbit_hits": doubling_hits,
        "doubling_orbit_trials": doubling_trials,
        "doubling_hits_by_component_count": doubling_by_components,
        "completion_alias_counterexamples": completion_examples,
        "maximum_modulus_bits": maximum_bits,
    }


if __name__ == "__main__":
    print(check())
