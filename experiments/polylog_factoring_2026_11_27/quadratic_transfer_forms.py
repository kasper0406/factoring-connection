"""Exact integral normal forms for quadratic maps of unit residual resultant."""
from fractions import Fraction
from math import gcd


def quad_change(form, v, w):
    """Coefficients in ascending X degree after substituting the columns v,w."""
    c, b, a = form
    x, y = v
    z, t = w
    return (a*z*z+b*z*t+c*t*t, 2*a*x*z+b*(x*t+y*z)+2*c*y*t,
            a*x*x+b*x*y+c*y*y)


def bezout(a, b):
    rem, r = a, b
    x0, x1, y0, y1 = 1, 0, 0, 1
    while r:
        q = rem//r
        rem, r = r, rem-q*r
        x0, x1, y0, y1 = x1, x0-q*x1, y1, y0-q*y1
    assert abs(rem) == 1
    return x0*rem, y0*rem


def normal_form(f, g):
    """Give an integral input basis and output basis relating the pair to a standard map."""
    c, b, a = f
    C, B, A = g
    u, v, w = a*B-b*A, a*C-c*A, b*C-c*B
    delta = v*v-u*w
    if abs(delta) != 1:
        raise ValueError("the residual resultant must be a unit")

    def apply(x):
        return (-v*x[0]-w*x[1], u*x[0]+v*x[1])

    if delta == 1:
        # Extend a primitive fixed vector e to a unimodular basis e,h.
        pair = (w, -v-1) if w or v+1 else (v-1, -u)
        content = gcd(*pair)
        e = tuple(x//content for x in pair)
        ax, ay = bezout(*e)
        h = (-ay, ax)
        th = apply(h)
        k = (th[0]+h[0])*h[1]-(th[1]+h[1])*h[0]
        h = (h[0]-(k//2)*e[0], h[1]-(k//2)*e[1])
        if k % 2:
            e, h = h, apply(h)
            name = 'sum'
        else:
            name = 'squares'
    else:
        # det(x,T*x) is definite with determinant 1. Gauss-reduce this binary form.
        sign = 1 if u > 0 else -1
        def dot(x, y):
            return sign*(u*x[0]*y[0]+v*(x[0]*y[1]+x[1]*y[0])+w*x[1]*y[1])
        e, h = (1, 0), (0, 1)
        while True:
            if dot(h, h) < dot(e, e):
                e, h = h, e
            k = (Fraction(dot(e, h), dot(e, e))+Fraction(1, 2))//1
            if not k:
                break
            h = (h[0]-k*e[0], h[1]-k*e[1])
        assert dot(e, e) == 1
        h = apply(e)
        name = 'difference'
    assert abs(e[0]*h[1]-e[1]*h[0]) == 1
    output = []
    for form in (f, g):
        C, B, A = quad_change(form, e, h)
        if name == 'squares':
            assert B == 0
            output.append((A, C))
        else:
            assert C == (A if name == 'sum' else -A)
            output.append((A, B))
    assert abs(output[0][0]*output[1][1]-output[0][1]*output[1][0]) == 1
    return name, (e, h), tuple(output)


def remove_switch(n, r, target, f, g, order):
    """For orders 1 and 2 remove the determinant-n switch in integral coordinates."""
    if order == 1:
        parts = [divmod(a-target*b, n) for a, b in zip(f, g)]
        if any(rem for _, rem in parts):
            raise ValueError("invalid output line")
        return tuple(q for q, _ in parts), tuple(g)
    if order == 2:
        # The source rows are X-rY and nY, in that order.
        out = []
        for form in (f, g):
            c, b, a = form
            C, v = divmod(c+r*b+r*r*a, n*n)
            B, w = divmod(b+2*r*a, n)
            if v or w:
                raise ValueError("invalid source order")
            out.append((C, B, a))
        return tuple(out)
    raise ValueError("expected order one or two")
