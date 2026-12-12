"""Cross-check diagonal slicing and suffix lifts at scaled frontiers."""
from collections import Counter
from math import isqrt


def check(M, m, J, N, t, q):
    W = M*t
    P = N//W*W
    D = 1 << ((J.bit_length()-1)//2)
    rows, cols = Counter(), Counter()
    lifts = {}
    T = 0
    for d in range(max(2, P//M), isqrt(N-1)+1):
        if q>1 and d%2==0:
            continue
        lo, hi = max(d+1,(P+d-1)//d), min(M,(P+W+d-1)//d)
        z = N*pow(d,-1,q)%q if q>1 else 0
        for e in range(lo+(z-lo)%q,hi,q):
            T += 1
            a,b = M-d,M-e
            s = a+b
            assert P <= M*M-M*s+a*b < P+W and a*(s-a)%q == N%q
            assert (2*M-s)**2-4*d*e == (2*a-s)**2
            key = (d%m,e%m)
            if q==m*J:
                assert ((a-b)%D==0) == ((a*a-N)%D==0)
                if (a-b)%D==0:
                    continue
                assert lifts.setdefault((s,key),a%(q//D)) == a%(q//D)
            rows[key]+=1
            cols[d//m,e//m]+=1
    if M<=512:
        direct = sum(1 for a in range(1,M-1) for b in range(1,a)
                     if (M-a)**2<N and ((M-a)*(M-b)^N)<W
                     and ((M-a)*(M-b)^N)&(q-1)==0)
        assert T==direct
    return T, sum(rows.values()), max(rows.values(),default=0), max(cols.values(),default=0)


for M,m,H,J,B in [(512,8,90,16,8),(4096,16,513,64,4),(16384,32,5301,256,32)]:
    N = (M-H)**2 | (3 if M<16384 else 1)
    stages = {(B,1<<k) for k in range((m*J).bit_length())}
    stages |= {(1<<k,m*J) for k in range(B.bit_length()-1,M.bit_length())}
    hits = [check(M,m,J,N,t,q) for t,q in sorted(stages)]
    joint = check(M,m,J,N,B,m*J)
    print(f"M={M} m={m} N={N} J={J} B={B} stages={len(stages)} "
          f"joint(T,kept,R,C)={joint} nonempty={sum(bool(t) for t,*_ in hits)}")
