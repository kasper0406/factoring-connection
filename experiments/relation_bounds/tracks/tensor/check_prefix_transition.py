"""Integer-only tests for prefix-transition.md. Run with assertions enabled."""
from collections import Counter, defaultdict


def thresholds(M, m, N):
    # Reconstruct each threshold from the bulk and the extra diagonals.
    cuts = set()
    for r in range(2*M.bit_length()-1):
        W = M*M >> r
        P = N//W*W
        cuts.update((P, P+W))
    extra = 0
    for C in cuts:
        deficit = M*M-C
        limit = deficit//M
        stop = (deficit*M*M+deficit**2)//(M**3)
        assert stop-limit <= (deficit**2+M**3-1)//M**3
        extra = max(extra, stop-limit)
        masks = defaultdict(set)
        for x in range(0, M, m):
            for y in range(0, M, m):
                columns = Counter()
                for u in range(m):
                    for v in range(m):
                        d, e = x+u, y+v
                        a, b = M-d, M-e
                        s = a+b
                        bulk = s <= limit
                        diag = s <= stop and a*(s-a) >= M*s-deficit
                        assert (bulk or diag) == (d*e >= C)
                        if (bulk or diag) and 1 < d < e and d*d < N:
                            columns[0 if bulk else s] |= 1 << (u*m+v)
                for key, col in columns.items():
                    masks[key].add(col)
        assert all(len(cols) <= (48 if key else 24) for key, cols in masks.items())
    print(f'M={M} m={m} N={N} thresholds={len(cuts)} max_extra_budget={extra}')


def strip(M, m, S, restricted):
    N = M*(M-S)+1
    assert 16*M <= S*S and 4*m*S <= M and m % 2 == 0
    P = N//M*M
    columns = defaultdict(list)
    counts = Counter()
    # Enumerate e via the original product inequalities, without the carry rule.
    for d in range(P//M, M):
        for e in range((P+d-1)//d, min(M, (P+M+d-1)//d)):
            if restricted and not (1 < d < e and d*d < N):
                continue
            c = (M-d)*(M-e)//M
            assert 2*M-d-e == S+c
            row = (d % m, e % m)
            assert (-sum(row)-S) % m == c % m
            columns[d//m, e//m].append((row, c))
            counts[c] += 1
    T = sum(counts.values())
    last = S*S//(16*M)
    assert T <= 2*S
    assert all(M <= 4*S*counts[c] and S*counts[c] <= 6*M for c in range(last+1))
    blocks = Counter()
    for entries in columns.values():
        cs = {c for row, c in entries}
        assert max(cs)-min(cs) <= 1
        if any(c % 2 == 0 and c <= last for c in cs):
            kept = [c for row, c in entries if (-sum(row)-S) % 2 == 0]
            assert len(set(kept)) == 1 and kept[0] <= last
            blocks[kept[0] % m] += len(kept)
    F = sum(blocks.values())
    peak = max(blocks.values())
    assert 128*F >= S and S*peak <= 6*(1+last//m)*M
    cert = (1024*F-T+1024*peak-1)//(1024*peak)
    print(f'M={M} m={m} S={S} restricted={restricted} T={T} '
          f'kept={F} blocks={len(blocks)} max_block={peak} rank_certificate={cert}')


def examples(M, D):
    targets = Counter((M-a)*(M-b)
                      for a in range(3*D//4+1, D, 2)
                      for b in range(D//4+1, D//2, 2))
    assert 64*len(targets)*(M+D*D) >= D*D*M
    assert all((M-D)**2 < N <= (M-D//2)**2 and N % 2 for N in targets)
    assert max(targets.values())*M <= M+D*D
    print(f'M={M} D={D} distinct={len(targets)} max_multiplicity={max(targets.values())}')


if __name__ == '__main__':
    for H in (1, 16, 47, 63):
        thresholds(128, 8, (128-H)**2 | 1)
    for S in (1 << 14, 1 << 16, 1 << 17):
        for restricted in (False, True):
            strip(1 << 24, 32, S, restricted)
    for D in (128, 512, 2048):
        examples(1 << 16, D)
