"""Public-input construction and direct checks of both frontier minors. Python 3.10+."""
from collections import defaultdict
from math import isqrt


def bounds(n, N, r):
    M = 1 << n
    assert M*M//4 <= N < M*M and N % 2
    W = 1 << (2*n-r)
    return M, N//W*W, W


def verify(n, N, l, k, r, rows, cols, triangular):
    M, P, W = bounds(n, N, r)
    m = 1 << (2*l)
    assert len(set(rows)) == len(rows) == len(set(cols)) == len(cols)
    for i, (u, v) in enumerate(rows):
        assert 0 <= u < m and 0 <= v < m
        for j, (x, y) in enumerate(cols):
            assert x % m == y % m == 0
            d, e = x+u, y+v
            assert 1 < d < e < M and d*d < N
            hit = P <= d*e < P+W and (d*e-N) % (1 << k) == 0
            assert hit == (i >= j if triangular else i == j)
    return len(rows)


def low_front(n, N, l, r):
    # Interior K by K block for all r <= l. If r < 2 use the 2-bit subprefix.
    m, J, K = 1 << (2*l), 1 << l, 1 << (3*l)
    M, P, W = bounds(n, N, max(r, 2))
    x = (isqrt(P)//K-2)*K
    y = (P+x*K-1)//(x*K)*K
    assert x>1 and x+K <= isqrt(P) and y+K <= M and (x+K)*(y+K)<P+W
    lines = {}
    for u in range(1, J, 2):
        iv = pow(u, -1, m)
        v = (N*iv) % m
        a, b = -N*iv**2 % J, (N-u*v)//m*iv % J
        lines[a] = (u,v,b)
    assert len(lines)==J//8
    best = {}
    for s in range(J):
        by_t = {(a*s+b)%J:(u,v) for a,(u,v,b) in lines.items()}
        if len(by_t)>len(best):
            best, s0 = by_t, s
    assert len(best)*4*(l-1) >= J
    return verify(n,N,l,3*l,r,list(best.values()),[(x+m*s0,y+m*t) for t in best],False)


def high_front(n, N, l, k):
    m, Q = 1 << (2*l), 1 << max(k,2*l)
    M, P, W = bounds(n,N,l)
    groups=defaultdict(dict)
    for a in range(1,Q,2):
        b = N*pow(a,-1,Q) % Q
        x,y = a//m*m,b//m*m
        groups[x,y][a+b-x-y] = (a-x,b-y)
    x0,y0 = max(groups,key=lambda g:len(groups[g]))
    sums=groups[x0,y0]
    assert len(sums)*16*Q*Q.bit_length() >= m*m
    assert len(sums)*16*(3*l+1)>=1 << l
    H = (x0+y0)//2
    H += ((isqrt(P)+1+Q-H+Q//2-1)//(Q//2))*(Q//2)
    assert (H-Q)**2>=P and (H-2*Q)**2<=P
    rows,cols=[],[]
    for w in sorted(sums):
        # z^2 should approximate H^2-P+H(w-1/2). Work with the doubled radicand.
        twice = 2*(H*H-P)+H*(2*w-1)
        z0=(H-x0)%Q
        z=z0+Q*((isqrt(twice//2)-z0+Q//2)//Q)
        assert abs(2*z*z-twice)*4 < H
        assert (H-z)%Q==x0 and (H+z)%Q==y0
        rows.append(sums[w])
        cols.append((H-z,H+z))
    return verify(n,N,l,k,l,rows,cols,True)


def main():
    for l in (3,4,5,6):
        n = 9*l+18
        M = 1 << n
        for N in (M*M//4+1, 7*M*M//13 | 1, M*M-1):
            # For larger sizes the entrywise verification is quadratic in the minor size.
            # Sample distinct suffix depths including the two transitions.
            ks = list(range(3*l+1)) if l<=4 else [0,2*l,2*l+1,3*l-1,3*l]
            low = [low_front(n,N,l,r) for r in range(l+1)]
            high = [high_front(n,N,l,k) for k in ks]
            print(f"l={l} n={n} N={N} low={len(low)} min={min(low)} high={len(high)} min={min(high)}")


if __name__=="__main__":
    main()
