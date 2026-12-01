"""Arithmetic checks for the matrix Fourier sum and the quadratic norm cone."""
from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt, prod


def monic_quotient(numerator, denominator):
    r = list(numerator)
    q = [0] * (len(r) - len(denominator) + 1)
    for i in reversed(range(len(q))):
        q[i] = r[i + len(denominator) - 1]
        for j, v in enumerate(denominator):
            r[i+j] -= q[i] * v
    assert not any(r)
    return q


def cyclotomic(n, cache):
    if n not in cache:
        out = [-1] + [0]*(n-1) + [1]
        for d in range(1, n):
            if n % d == 0:
                out = monic_quotient(out, cyclotomic(d, cache))
        cache[n] = out
    return cache[n]


def character_sum_is(hist, answer, phi):
    # A histogram evaluates to the claimed integer at a primitive Nth root
    # iff the cyclotomic polynomial divides its difference from that integer.
    coefficients = list(hist)
    coefficients[0] -= answer
    monic_quotient(coefficients, phi)


def gl2_fourier(n, a, b):
    # Sum over [[x,u],[v,y]] with frequency diag(a,b). Group u*v by residue.
    counts = Counter(i*j % n for i in range(n) for j in range(n))
    unit_counts = [sum(m for z,m in counts.items() if gcd(t-z, n) == 1)
                   for t in range(n)]
    hist = [0]*n
    for x,y in product(range(n), repeat=2):
        hist[(a*x+b*y) % n] += unit_counts[x*y % n]
    return hist


def lucas_product(n, s, h):
    # Product (p^i-1)(q^i-1) from s=p+q and n=pq.
    previous, current, power, answer = 2, s, n, 1
    for _ in range(h):
        answer *= power + 1 - current
        previous, current = current, s*current-n*previous
        power *= n
    return answer


def decode_exact_product(n, h, target):
    lo, hi = isqrt(4*n), n//3+3
    if lo*lo < 4*n:
        lo += 1
    while lo < hi:
        mid = (lo + hi)//2
        if lucas_product(n, mid, h) > target:
            lo = mid+1
        else:
            hi = mid
    assert lucas_product(n,lo,h) == target
    return (lo-isqrt(lo*lo-4*n))//2


def jacobi(a, n):
    sign = 1
    a %= n
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3,5):
                sign = -sign
        if a % 4 == n % 4 == 3:
            sign = -sign
        a,n = n%a,a
    return sign if n == 1 else 0


def unit_count(n, d):
    return sum(gcd(x*x-d*y*y, n)==1 for x,y in product(range(n),repeat=2))


def sample_field_parameter(n):
    return next(d for d in range(2,n) if jacobi(d,n)==-1)


def split_from_counts(n, control, mixed):
    factor = gcd(n, control)
    if factor == 1:
        factor = gcd(n, control+mixed)
    assert 1 < factor < n and n % factor == 0
    return factor


def decode_offgrid(n, m, g, characteristic):
    # Equalities modulo Phi_m are constant-vector differences on Z/m.
    candidates = []
    for a in range(1,m):
        diff = [(g[j]-g[(j-a)%m] - int(j==0) + int(j==n%m)) % characteristic
                for j in range(m)]
        if len(set(diff)) == 1:
            candidates.append(a)
    assert len(candidates)==1
    return candidates[0]


def factor_offgrid(n, cone, characteristic):
    # In the experiment this direct public enumeration supplies the count oracle.
    residue, modulus, queries = 0, 1, 0
    for m in (2,3,5,7,11,13,17,19,23):
        if gcd(m,characteristic*n)!=1:
            continue  # skip even genuine gcd shortcuts to exercise the full decoder
        counts = [0]*m
        for x,y in cone:
            if characteristic == 3 or x % 2 == 0:
                counts[y%m] = (1+counts[y%m]) % characteristic
        if characteristic == 3:
            counts = [2*c % 3 for c in counts]  # G=(B+1)/2 modulo 3
            counts[0] = (counts[0]+2) % 3
        a = decode_offgrid(n,m,counts,characteristic)
        residue += modulus*((a-residue)*pow(modulus,-1,m)%m)
        modulus *= m
        queries += 1
        if modulus>n:
            assert 1<residue<n and n%residue==0
            return residue,queries
    raise ValueError("insufficient test primes")


def check():
    primes = [3,5,7,11,13,17,19]
    cache = {}
    gl_checks = cone_checks = counts_checks = precision_checks = 0
    probes = Counter()
    for p,q in combinations(primes,2):
        n = p*q
        D = sample_field_parameter(n)
        inert,split = (p,q) if pow(D,(p-1)//2,p)==p-1 else (q,p)
        control,mixed = unit_count(n,1),unit_count(n,D)
        assert control == ((p-1)*(q-1))**2
        assert mixed == (inert**2-1)*(split-1)**2
        assert split_from_counts(n,control % n,mixed % n) in (p,q)
        counts_checks += 1
        for h in (1,2,4,13):
            value = prod((p**j-1)*(q**j-1) for j in range(1,h+1))
            assert decode_exact_product(n,h,value)==p
            den = n**(h*(h+1)//2)
            for neighbor in (p+q-1,p+q+1):
                if neighbor**2>=4*n and neighbor<=n//3+3:
                    assert 3*n*abs(lucas_product(n,neighbor,h)-value)>=2*den
            precision_checks += 1
        cone = [(x,y) for x,y in product(range(n),repeat=2) if (x*x-D*y*y)%n==0]
        assert len(cone) == 2*split-1
        for characteristic in (2,3):
            recovered, probe_count = factor_offgrid(n,cone,characteristic)
            assert recovered == inert
            probes[characteristic] += probe_count
        if n <= 77:
            phi = cyclotomic(n, cache)
            for a,b in ((0,0),(1,0),(1,1),(0,1),(2,0),(p,q),(p,1)):
                answer = 1
                for s in (p,q):
                    rank = int(a%s!=0)+int(b%s!=0)
                    answer *= (-1)**rank * s * prod(s**i-1 for i in range(1,3-rank))
                character_sum_is(gl2_fourier(n,a,b),answer,phi)
                gl_checks += 1
            # Exhaust all frequencies on the small rings and verify exactly at a
            # primitive root by reducing the sparse histogram modulo Phi_N.
            if n <= 35:
                for u,v in product(range(n),repeat=2):
                    multiple = int((u*u*D-v*v)%split==0)
                    extra = int(u%split==v%split==0)
                    hist = [0]*n
                    for x,y in cone:
                        hist[(u*x+v*y)%n] += 1
                    character_sum_is(hist,(multiple+extra)*split-1,phi)
                    cone_checks += 1
    print(f"GL2 character sums {gl_checks}; norm-cone character sums {cone_checks}; "
          f"two-count modular decodings {counts_checks}; corank decodings {precision_checks}; "
          f"off-grid readings {dict(probes)} for {counts_checks} factorizations per characteristic")


if __name__ == '__main__':
    check()
