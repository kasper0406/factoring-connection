"""Factor-free direct and reverse integral norm search in the Shanks power order."""
from math import isqrt
from sympy import integer_nthroot, Poly, symbols
from sympy.polys.domains import ZZ


def norm(t, r, s, v):
    """Norm of r+s*theta+v*sigma(theta), with sigma(theta)=-1-1/theta."""
    return (r**3 + t*(s+v)*r*r
            + ((t*t+t+3)*s*v - (t+3)*(s*s+v*v))*r
            + s**3 + v**3 + 3*s*v*v - (t*t+3*t+6)*s*s*v)


def ceil_root(n, k):
    root, exact = integer_nthroot(n, k)
    return int(root) + int(not exact)


def direct(target, t):
    """Return representatives covering every unit class of elements of this norm."""
    if target < 1 or t < 7:
        raise ValueError("expected positive norm and Shanks parameter at least seven")
    k = ceil_root((64*target+t-1)//t, 3)
    x = symbols("x")
    result = set()
    for s in range(-k, k+1):
        for v in range(-k, k+1):
            coeffs = [1, t*(s+v), (t*t+t+3)*s*v-(t+3)*(s*s+v*v),
                      norm(t, 0, s, v)-target]
            poly = Poly.from_list(coeffs, x, domain=ZZ)
            for root in poly.ground_roots():
                if root.is_Integer:
                    result.add((int(root), s, v))
    return result


def integer_roots2(a, b, c):
    if a == 0:
        return {-c//b} if b and c % b == 0 else set()
    disc = b*b-4*a*c
    if disc < 0:
        return set()
    root = isqrt(disc)
    if root*root != disc:
        return set()
    return {z//(2*a) for z in (-b+root, -b-root) if z % (2*a) == 0}


def reverse(target, ratio):
    """Find every t>=max(7,ceil(target/ratio)) representing a noncube target."""
    if target < 2 or ratio < 1 or integer_nthroot(target, 3)[1]:
        raise ValueError("expected positive integer ratio and positive noncube target")
    low = max(7, (target+ratio-1)//ratio)
    k = ceil_root(64*ratio, 3)
    max_offset = 2*ceil_root(ratio, 2) + 3*k
    result = {}
    for s in range(-k, k+1):
        for v in range(-k, k+1):
            if s == v == 0:
                continue
            for slope in {0, s, v}:
                for offset in range(-max_offset, max_offset+1):
                    c = norm(0, offset, s, v) - target
                    plus = norm(1, offset-slope, s, v) - target
                    minus = norm(-1, offset+slope, s, v) - target
                    b = (plus-minus)//2
                    a = (plus+minus)//2-c
                    assert a or b or c
                    for t in integer_roots2(a, b, c):
                        if t >= low:
                            r = offset-slope*t
                            assert norm(t, r, s, v) == target
                            result.setdefault(t, set()).add((r, s, v))
    return result
