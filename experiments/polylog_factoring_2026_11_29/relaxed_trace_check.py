"""Check trace-magnitude decoding and the public Jacobi estimators on small semiprimes."""
from math import gcd, sqrt


def jacobi(a, n):
    """Jacobi symbol by quadratic reciprocity, given only the odd modulus."""
    a %= n
    sign = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                sign = -sign
        if a % 4 == n % 4 == 3:
            sign = -sign
        a, n = n % a, a
    return sign if n == 1 else 0


def trace_table(s, a):
    """Factor-assisted validation labels, computed independently by point counting."""
    roots = [0] * s
    for y in range(s):
        roots[y*y % s] += 1
    offsets = [(x**3 + a*x) % s for x in range(s)]
    return [s - sum(roots[(b+c) % s] for c in offsets) for b in range(s)]


def expected_variance(s, a):
    return s - 1 - jacobi(-3, s) - jacobi(-a * pow(3, -1, s), s)


def check_ensemble(p, q):
    """Exhaust all curves, including singular ones, for two small factored fixtures."""
    n = p*q
    tp = [trace_table(p, a) for a in range(p)]
    tq = [trace_table(q, a) for a in range(q)]
    trace_energy = 0
    product_energy = 0
    for a in range(n):
        for b in range(n):
            ap = tp[a % p][b % p]
            aq = tq[a % q][b % q]
            trace_energy += (q*ap+p*aq)**2
            product_energy += (ap*aq)**2
    assert trace_energy == n*n*(n*(p+q)-(p+q)**2+2*n)
    assert product_energy == n*n*(p-1)*(q-1)


def check(p, q, a):
    n = p*q
    tp, tq = trace_table(p, a), trace_table(q, a)
    for s, table in ((p, tp), (q, tq)):
        assert sum(table) == 0
        assert sum(t*t for t in table) == s*expected_variance(s, a)

    # This short weighted candidate has public coefficients, offsets and evaluations.
    weighted_offsets = [(3, 0), (-2, 1+a), (5, 8+2*a), (1, 27+3*a)]
    covariance = [0, 0]
    trace_energy = 0
    estimator_energy = 0
    residual_energy = 0
    for b in range(n):
        estimate = sum(w*jacobi(b+c, n) for w, c in weighted_offsets)
        u, v = q*tp[b % p], p*tq[b % q]
        covariance[0] += u*estimate
        covariance[1] += v*estimate
        trace_energy += (u+v)**2
        estimator_energy += estimate**2
        residual_energy += (u+v-estimate)**2
    assert covariance == [0, 0]
    assert residual_energy == trace_energy + estimator_energy
    assert trace_energy == n*(q*q*expected_variance(p, a) + p*p*expected_variance(q, a))

    # Pick the first smooth curve on which each orientation occurs. Verify twists
    # against fresh point counts using representatives for all four CRT sign pairs.
    signs = {}
    for d in range(1, n):
        if gcd(d, n) == 1:
            signs.setdefault((jacobi(d, p), jacobi(d, q)), d)
        if len(signs) == 4:
            break
    orientations = set()
    for b in range(n):
        if gcd(4*a**3+27*b*b, n) != 1:
            continue
        u, v = q*tp[b % p], p*tq[b % q]
        if not u or not v or (abs(u) > abs(v)) in orientations:
            continue
        dominant_p = abs(u) > abs(v)
        orientations.add(dominant_p)
        magnitudes = {}
        for (ep, eq), d in signs.items():
            ap = trace_table(p, d*d*a)[d**3*b % p]
            aq = trace_table(q, d*d*a)[d**3*b % q]
            td = q*ap + p*aq
            assert td == ep*u + eq*v
            assert (td*(u+v) > 0) == ((ep if dominant_p else eq) == 1)
            h = magnitudes.setdefault(jacobi(d, n), abs(td))
            assert h == abs(td)
        hi, lo = magnitudes.values()
        assert sorted((hi+lo, abs(hi-lo))) == sorted((2*abs(u), 2*abs(v)))
        if len(orientations) == 2:
            break
    assert len(orientations) == 2
    return sqrt(trace_energy/n), sqrt(residual_energy/n)


if __name__ == '__main__':
    for p, q in ((5, 7), (11, 19)):
        check_ensemble(p, q)
        print(f'N={p*q}: both energy identities passed over all {p*p*q*q} curves')
    for p, q, a in ((11, 19, 3), (29, 43, 1), (71, 83, 3), (127, 139, 3)):
        baseline, sampled = check(p, q, a)
        print(f'N={p*q}, A={a}: zero RMSE {baseline:.3f}, weighted RMSE {sampled:.3f}, both covariances 0')
