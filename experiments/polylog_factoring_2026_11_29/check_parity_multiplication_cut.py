"""Check identity minors of the low/high multiplication matrix using modular inversion."""

def check_slice(target, half_bits):
    m = 1 << half_bits
    modulus = m * m
    slopes = {}
    for u in range(1, m, 2):
        inv = pow(u, -1, m)
        slope = (-target * inv * inv) % m
        slopes.setdefault(slope, u)
    assert len(slopes) == m // 8

    best = 0
    for s in range(m):
        witnesses = {}
        for u in slopes.values():
            # Solve the original product congruence directly. High halves of
            # the second operand select columns for this fixed s.
            partner = target * pow(u + m * s, -1, modulus) % modulus
            t, v = divmod(partner, m)
            witnesses.setdefault(t, (u, v))

        best = max(best, len(witnesses))
        if half_bits <= 5:
            for t, (u, v) in witnesses.items():
                for other in witnesses:
                    product = (u + m * s) * (v + m * other)
                    assert (product % modulus == target % modulus) == (other == t)

    assert best * 4 * (half_bits - 1) >= m
    return best


if __name__ == "__main__":
    for half_bits in range(3, 6):
        modulus = 1 << (2 * half_bits)
        for target in range(1, modulus, 2):
            check_slice(target, half_bits)
    print("Verified every odd target modulo 64, 256 and 1024.")

    for half_bits in (7, 9, 11):
        best = check_slice(13231, half_bits)
        print(f"N=13231, half width {half_bits}, largest fixed-s identity minor found: {best}")
