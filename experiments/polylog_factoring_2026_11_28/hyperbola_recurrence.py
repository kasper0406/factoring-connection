"""Check the Hensel-row compression of the clipped modular hyperbola."""

from math import gcd, isqrt
from random import Random


def residue_class_count(limit, residue, modulus):
    """Count z in [0, limit] with z congruent to residue modulo modulus."""
    residue %= modulus
    if residue > limit:
        return 0
    return (limit - residue) // modulus + 1


def compressed_row(n, c0, digit, a, selector):
    """Count (y,t) in one lower row without enumerating y or quotient q.

    x = a + n*y, 0 <= y < n, and 0 <= t < n*(n+1)/2.
    The equation is x*(t-x) = (c0+n*digit*selector)^2 modulo n^2.
    """
    a %= n
    if gcd(a, n) != 1:
        return 0
    modulus = n * n
    inverse = pow(a, -1, modulus)
    base = (a + c0 * c0 * inverse) % modulus
    upper_offset = base // n
    slope = (1 - c0 * c0 * inverse * inverse) % n
    shift = (2 * c0 * digit * inverse) % n
    image_gcd = gcd(slope, n)
    image_residue = (upper_offset + selector * shift) % image_gcd
    half = (n - 1) // 2
    return image_gcd * residue_class_count(half, image_residue, image_gcd)


def direct_row(n, c0, digit, a, selector):
    """Independent O(n) enumeration of the same row."""
    modulus = n * n
    cap = n * (n + 1) // 2
    target = (c0 + n * digit * selector) ** 2 % modulus
    total = 0
    for y in range(n):
        x = (a + n * y) % modulus
        if gcd(x, modulus) != 1:
            continue
        t = (x + target * pow(x, -1, modulus)) % modulus
        total += t < cap
    return total


def signed_contrast(n, c0, digit, start, width, alpha, beta, method):
    """Sum the two-row contrast with the public half-interval sign."""
    half = (n - 1) // 2
    total = 0
    for raw in range(start, start + width):
        a = raw % n
        sign = 1 if (alpha * raw + beta) % n <= half else -1
        total += sign * (
            method(n, c0, digit, a, 1) - method(n, c0, digit, a, 0)
        )
    return total


def exceptional_rows(p, q, c0):
    """Generate unit rows where the affine Hensel slope is noninvertible."""
    n = p * q
    rows = set()
    for prime, cofactor in ((p, q), (q, p)):
        for sign in (-1, 1):
            residue = sign * c0 % prime
            for k in range(cofactor):
                a = residue + prime * k
                if a < n and gcd(a, n) == 1:
                    rows.add(a)
    return rows


def interval_product_factor(n, c0):
    """Public product-tree control around c0, returning a verified divisor.

    One of c0+p or c0-p exposes the least prime divisor p <= sqrt(n).  The
    tree is deliberately materialised so its power-sized cost is charged.
    """
    radius = isqrt(n)
    values = []
    for offset in range(1, radius + 1):
        values.append(((c0 + offset) ** 2 - c0 * c0) % n)
        values.append(((c0 - offset) ** 2 - c0 * c0) % n)
    levels = [values]
    while len(levels[-1]) > 1:
        current = levels[-1]
        levels.append(
            [
                current[index]
                * (current[index + 1] if index + 1 < len(current) else 1)
                % n
                for index in range(0, len(current), 2)
            ]
        )
    stack = [(len(levels) - 1, 0)]
    gcd_nodes = 0
    while stack:
        level, index = stack.pop()
        divisor = gcd(levels[level][index], n)
        gcd_nodes += 1
        if 1 < divisor < n:
            return divisor, len(values), sum(len(row) for row in levels[1:]), gcd_nodes
        if divisor == n and level:
            child = 2 * index
            if child + 1 < len(levels[level - 1]):
                stack.append((level - 1, child + 1))
            stack.append((level - 1, child))
    return None, len(values), sum(len(row) for row in levels[1:]), gcd_nodes


def scaling_control(p, q):
    n = p * q
    c0 = 2
    digit = n // 3
    rows = exceptional_rows(p, q, c0)
    proper = full = nonzero = 0
    values = {}
    for a in rows:
        inverse = pow(a, -1, n)
        image_gcd = gcd((a * a - c0 * c0) * inverse * inverse % n, n)
        if image_gcd == n:
            full += 1
        else:
            proper += 1
        delta = compressed_row(n, c0, digit, a, 1) - compressed_row(
            n, c0, digit, a, 0
        )
        if delta:
            nonzero += 1
            values[a] = delta
    # Count changes in the full row sequence without evaluating ordinary rows.
    candidates = {0, n}
    for a in values:
        candidates.add(a)
        candidates.add(a + 1)
    ordered = sorted(x for x in candidates if 0 <= x <= n)
    transitions = 0
    previous = 0
    for position in ordered:
        current = values.get(position, 0) if position < n else 0
        if current != previous:
            transitions += 1
        previous = current
    assert len(rows) == 2 * p + 2 * q - 8
    assert full == 4
    assert proper == 2 * p + 2 * q - 12
    divisor, leaves, products, gcd_nodes = interval_product_factor(n, c0)
    assert divisor is not None and 1 < divisor < n and n % divisor == 0
    return {
        "N": n,
        "bits": n.bit_length(),
        "exceptional_rows": len(rows),
        "proper_gcd_rows": proper,
        "nonzero_contrast_rows": nonzero,
        "contrast_transitions": transitions,
        "product_tree_divisor": divisor,
        "product_tree_leaves": leaves,
        "product_tree_multiplications": products,
        "product_tree_gcd_nodes": gcd_nodes,
    }


def check():
    rng = Random(314159)
    row_checks = contrast_checks = 0
    for n in (9, 15, 21, 25, 35, 45, 77):
        modulus = n * n
        for _ in range(8):
            c0 = rng.randrange(1, modulus)
            while gcd(c0, n) != 1:
                c0 = rng.randrange(1, modulus)
            digit = rng.randrange(n)
            for a in range(n):
                for selector in (0, 1):
                    assert compressed_row(n, c0, digit, a, selector) == direct_row(
                        n, c0, digit, a, selector
                    )
                    row_checks += 1
            start = rng.randrange(-n, n)
            width = rng.randrange(1, n + 1)
            alpha = rng.randrange(1, n)
            beta = rng.randrange(n)
            got = signed_contrast(
                n, c0, digit, start, width, alpha, beta, compressed_row
            )
            expected = signed_contrast(
                n, c0, digit, start, width, alpha, beta, direct_row
            )
            assert got == expected
            contrast_checks += 1
    scaling = [
        scaling_control(101, 103),
        scaling_control(211, 223),
        scaling_control(503, 509),
        scaling_control(1009, 1013),
    ]
    factor_controls = 0
    for n in (9, 15, 21, 25, 27, 45, 49, 81, 105, 315, 1575):
        for c0 in range(1, min(n, 25)):
            if gcd(c0, n) != 1:
                continue
            divisor, _, _, _ = interval_product_factor(n, c0)
            assert divisor is not None and 1 < divisor < n and n % divisor == 0
            factor_controls += 1
    return {
        "row_checks": row_checks,
        "signed_contrast_checks": contrast_checks,
        "all_input_factor_controls": factor_controls,
        "scaling_controls": scaling,
    }


if __name__ == "__main__":
    print(check())
