"""Cross-check scaled frontiers and induced matching bounds with exact integers."""
from collections import defaultdict
from math import isqrt


def strip(M, m, N, W, q):
    P = N//W*W
    for d in range(2, isqrt(N-1)+1):
        if q > 1 and d % 2 == 0:
            continue
        lo = max(d+1, (P+d-1)//d)
        hi = min(M, (P+W+d-1)//d)
        residue = N*pow(d, -1, q) % q if q > 1 else 0
        for e in range(lo+(residue-lo) % q, hi, q):
            yield ((d % m, e % m), (d//m, e//m))


def check(M, m, N, W, q):
    edges = list(strip(M, m, N, W, q))
    T = len(edges)
    if M == 128:
        direct = {(d, e) for d in range(2, M) for e in range(d+1, M)
                  if d*d < N and (d*e ^ N) < W and (d*e ^ N) & (q-1) == 0}
        assert direct == {(m*x+u, m*y+v) for (u,v),(x,y) in edges}
        assert T == len(direct)
    rows, cols = defaultdict(set), defaultdict(set)
    for i, j in edges:
        rows[i].add(j)
        cols[j].add(i)
    if not T:
        return 0, 0.0, 0  # Zero by convention for an empty test table.
    R, C = max(map(len, rows.values())), max(map(len, cols.values()))
    forbidden_rows, forbidden_cols, matching = set(), set(), []
    for i, j in edges:
        if i not in forbidden_rows and j not in forbidden_cols:
            matching.append((i, j))
            forbidden_rows.update(cols[j])
            forbidden_cols.update(rows[i])
    assert 2*R*C*len(matching) >= T
    assert all((b in rows[a]) == (s == t) for s,(a,_) in enumerate(matching)
               for t,(_,b) in enumerate(matching))
    return T, T/(R*C), len(matching)


def main():
    for n, m, J in [(7, 8, 2), (9, 16, 2), (10, 16, 4)]:
        M = 1 << n
        stages = {(M*M >> r, m*J) for r in range((M*J//m).bit_length())}
        stages |= {(M*m//J, 1 << k) for k in range((m*J).bit_length())}
        assert min(W for W,q in stages) == M*m//J and max(q for W,q in stages) == m*J
        for N in (M*M//4+1, (7*M*M//13)|1, 3*M*M//4-1):
            values = [check(M, m, N, W, q) for W, q in sorted(stages)]
            mass, ratio, size = map(min, zip(*values))
            print(f"n={n} m={m} J={J} N={N} stages={len(stages)} "
                  f"min_mass={mass} min_T_over_RC={ratio:.5f} min_identity={size}")


if __name__ == "__main__":
    main()
