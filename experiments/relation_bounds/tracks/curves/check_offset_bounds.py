"""Certify explicit offset exclusions. See offset-bounds.md."""
from fractions import Fraction
from itertools import combinations
from math import isqrt, prod

import sympy as sp

from check_rsa import inputs


def gap(alpha, cap):
    """Bracket alpha by determinant-one neighbours. Verify the bracket."""
    if alpha.denominator <= cap:
        return Fraction(0)
    n, d = alpha.numerator, alpha.denominator
    a, b, c, e = 0, 1, 1, 0
    while d:
        q, rem = divmod(n, d)
        if b+q*e > cap:
            break
        a, b, c, e = c, e, a+q*c, b+q*e
        n, d = d, rem
    k = (cap-b)//e
    left, right = sorted((Fraction(a+k*c,b+k*e), Fraction(c,e)))
    # These conditions alone prove the minimum, independently of the search.
    assert left < alpha < right
    assert right.numerator*left.denominator-left.numerator*right.denominator == 1
    assert max(left.denominator,right.denominator) <= cap < left.denominator+right.denominator
    return min(alpha-left,right-alpha)


def certificates(n):
    x = isqrt(n)
    B = 2*x
    alpha = Fraction(n-x*x, B)
    assert 0 < alpha < 1

    def threshold(d, multiplier, exponent, constant, power):
        def excludes(h):
            H = 1 << h
            delta = gap(alpha, multiplier*H**exponent)
            return B >= 4*H and B*delta**d > constant*H**power

        low, high = 1, B.bit_length()
        assert excludes(low) and not excludes(high)
        while high-low > 1:
            mid = (low+high)//2
            if excludes(mid):
                low = mid
            else:
                high = mid
        H = 1 << low
        cap = multiplier*H**exponent
        assert gap(alpha,cap) == abs(alpha-alpha.limit_denominator(cap))
        return low

    linear = threshold(2,1,0,4096,4)
    broad = min(linear,threshold(2,18,2,240,4))
    minimal = min(linear,threshold(2,4,1,240,4))
    cubic = threshold(3,4,1,6480,6)
    integral = threshold(3,1,0,6480,6)
    node = threshold(3,1,0,2**20,8)
    return broad, minimal, linear, cubic, integral, node


def triangle():
    a,b,c,e,r,S,U = sp.symbols("a b c e r S U")
    f = ((U-r*S)**2 + (a*b*c-(a+b+c)*r**2)*S
         + (2*(a+b+c)*r-a*b-a*c-b*c-r**2)*U
         + (a*b+a*c+b*c)*r**2-2*a*b*c*r)
    for i,j,k in [(a,b,c),(b,a,c),(c,a,b)]:
        assert sp.expand(f.subs(U,i*S-i*i)-(i-r)**2*(S-i-j)*(S-i-k)) == 0
    disc = sp.Poly(sp.discriminant(f.subs(U,e*S-e*e),S),r)
    leading = a*a+b*b+c*c-2*(a*b+a*c+b*c)+2*(a+b+c)*e-3*e*e
    assert disc.degree() == 4 and sp.expand(disc.LC()-leading) == 0
    def term(i,j,k):
        return 4*r*r-4*(j+k)*r-i*i+i*(j+k)+3*j*k
    expected = ((a-b)*(a-c)*(b-c))**2*term(a,b,c)*term(b,c,a)*term(c,a,b)
    assert sp.factor(sp.resultant(leading,disc.as_expr(),e)-expected) == 0


def interpolation(S0,U0,t,offsets,r,expected):
    """Compute implicit curve independently, then rebuild from paired rows."""
    S,U = sp.symbols("S U")
    d = sp.degree(S0,t)
    raw = sp.resultant(S0-S,U0-U,t)
    f = sp.cancel(raw/sp.Poly(raw,U).LC())
    assert sp.Poly(f-(U-r*S)**d,S,U).total_degree() < d
    rows = {i:sp.Poly(U0-i*S0+i*i,t,domain=sp.QQ) for i in offsets}
    paired = {}
    for i,row in rows.items():
        if row.degree() != d:
            continue
        partners = []
        for j,other in rows.items():
            if i != j:
                partners += [j]*sp.gcd(row,other).degree()
        if len(partners) == d:
            paired[i] = partners
            restriction = (i-r)**d*prod(S-i-j for j in partners)
            assert sp.expand(f.subs(U,i*S-i*i)-restriction) == 0
    assert len(paired) == expected
    for i,k in combinations(paired,2):
        if k not in paired[i]:
            ratio = sp.cancel((i-r)/(k-r))
            assert max(abs(ratio.p),ratio.q) <= 2*max(map(abs,offsets))
    labels = list(paired)[:int(d)]
    points = {i:i*S-i*i for i in labels}
    g = (U-r*S)**d
    for i in labels:
        v = (i-r)**d*prod(S-i-j for j in paired[i])
        g += (v-(points[i]-r*S)**d)*prod(
            (U-points[j])/(points[i]-points[j]) for j in labels if j != i)
    assert sp.cancel(g-f) == 0
    vand = prod(abs(i-j) for i,j in combinations(labels,2))
    H = max(map(abs,offsets))
    q = sp.denom(r)
    poly = sp.Poly(q**d*vand*f.subs(S,-2*S),S,U,domain=sp.ZZ)
    assert poly.max_norm() <= q**d*vand*(6**d+d*12**d*3**(d-1))*H**(2*d)


def models():
    t = sp.Symbol("t")
    interpolation(-2*(4*t*t+43*t-30),-4800*t,t,[120,80,75,96,150],sp.Integer(0),5)
    interpolation(-(25*(t**3-5*t*t+7*t-2)+4*(t-1)),100*(2-t),t,
                  [0,-4,4,-20,-5],sp.Integer(0),3)
    # Clear the denominators of the off-centre labels.
    Q = (2*t*t-9*t-3)/20
    X,V = (t-7)*Q/2,(1-7*t)*Q-1
    labels = [1,-1,sp.Rational(11,5),-2,13]
    interpolation(-2*X*5,25*V,t,[int(5*i) for i in labels],sp.Integer(35),3)
    # A four-cycle with genuinely fractional degree drop.
    v = [0,3,9,1]
    r = sp.Rational(9,5)
    T = t
    vals = [(i*j-r*(i+j),i+j) for i,j in zip(v,v[1:]+v[:1])]
    curve = sp.interpolate(vals[:3],T)
    assert curve.subs(T,vals[3][0]) == vals[3][1]
    interpolation(curve,t+r*curve,t,v,r,4)


def main():
    for d in range(2,38):
        alpha = Fraction(1,d)+Fraction(1,79)
        for k in range(1,31):
            assert gap(alpha,k) == min(abs(alpha-Fraction(round(alpha*i),i))
                                       for i in range(1,k+1))
    triangle()
    models()
    print("Triangle resultant, four interpolations and 1080 direct gap checks passed")
    print("RSA | parabola | minimal | linear row | cubic | integer drop | node")
    for label,n in inputs().items():
        print(label,*certificates(n))


if __name__ == "__main__":
    main()
