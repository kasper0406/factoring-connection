"""Exhaustive small multiplication tables, using Python 3.10+ only."""
from math import comb, isqrt


def targets(M, m):
    vals = {(M-a)*(M-b) for a in range(1, m, 2) for b in range(1, a, 2)}
    assert len(vals) == comb(m//2, 2)
    return sorted(vals)


def binary_rank(columns):
    pivots = {}
    for c in columns:
        while c:
            i = c.bit_length()
            if i not in pivots:
                pivots[i] = c
                break
            c ^= pivots[i]
    return len(pivots)


def test(M, m, N):
    # Each entry is visited directly. Masks are indexed by (d mod m,e mod m).
    n = M.bit_length()-1
    assert M == 1 << n and M >= 16*m and M > m*m and N % 2 == 1
    columns = []
    for x in range(0, M, m):
        for y in range(0, M, m):
            valid = 0
            exact = [0]*(2*n+1)
            for u in range(m):
                for v in range(m):
                    d, e = x+u, y+v
                    if not (1 < d < e and d*d < N):
                        continue
                    bit = 1 << (u*m+v)
                    valid |= bit
                    last = 2*n-((d*e)^N).bit_length()
                    for r in range(last+1):
                        exact[r] |= bit
            columns.append((x*y, valid, exact))
    assert len({c[1] for c in columns if c[1]}) <= 8
    peak, approx_peak, loss, denom, dropped = 0, 0, 0, 0, 0
    for r in range(2*n+1):
        W = 1 << (2*n-r)
        P = N//W*W
        wide = W >= 8*m*M  # More aggressive than the proof's accuracy cutoff.
        actual, approx = [], []
        for lower, valid, exact in columns:
            mask = (valid if lower >= P else 0) if wide else exact[r]
            assert mask & ~exact[r] == 0
            if r < 2*n:
                assert exact[r+1] & ~mask == 0
            actual.append(exact[r])
            approx.append(mask)
        ones = sum(c.bit_count() for c in actual)
        errors = sum((a^b).bit_count() for a, b in zip(actual, approx))
        assert ones > 0
        if wide:
            t = W//M
            assert P == M*M-W and ones*64 >= t*t
            assert errors <= 2*t*m and binary_rank(approx) <= 8
            if errors*denom > loss*ones or not denom:
                loss, denom = errors, ones
            dropped += errors
        else:
            assert not errors
        # The proof bounds rank in every field. Here count distinct nonzero
        # columns as a field-independent upper bound and also compute F2 rank.
        blocks = 2+(W+M*m-1)//(M*m)
        assert len(set(actual)-{0}) <= 8+4*blocks
        peak = max(peak,binary_rank(actual))
        approx_peak = max(approx_peak,binary_rank(approx))
    return peak, approx_peak, loss/denom, dropped


def main():
    for M, m in ((128, 4), (256, 8), (512, 8), (512, 16)):
        ns = targets(M, m)
        cases = ns if M <= 256 else [ns[0], ns[len(ns)//2], ns[-1]]
        results = [test(M,m,N) for N in cases]
        print(f"M={M} m={m} targets={len(ns)} tested={len(cases)} "
              f"max_exact_rank={max(z[0] for z in results)} "
              f"max_approx_rank={max(z[1] for z in results)} "
              f"max_squared_relative_error={max(z[2] for z in results):.6f} "
              f"discarded_entries={sum(z[3] for z in results)}")
    M, m = 1 << 45, 1 << 6
    ns = targets(M,m)
    assert all(0 < M-isqrt(N) <= m for N in ns)
    print(f"n=45 m=64 distinct nonempty targets={len(ns)}")


if __name__ == "__main__":
    main()
