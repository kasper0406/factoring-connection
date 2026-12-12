"""Exact inverse and subalgebra checks for parameter-recovery.md."""
from math import gcd, isqrt
import sympy as sp

t, T, s = sp.symbols("t T s")


def inverse(x, u, expected):
    # Work over Q(t), then check specialised pairs by a different gcd over Q.
    a,b = (sp.expand(f.subs(t,T)-f) for f in (x,u))
    H = sp.gcd(sp.Poly(a,T,domain=sp.QQ.frac_field(t)),
               sp.Poly(b,T,domain=sp.QQ.frac_field(t))).monic()
    assert sp.expand(H.as_expr()-expected)==0
    for j in (39,661,1165223):
        q = sp.gcd(sp.Poly(a.subs(t,j),T,domain=sp.QQ),
                   sp.Poly(b.subs(t,j),T,domain=sp.QQ)).monic()
        assert sp.expand(q.as_expr()-expected.subs(t,j))==0
    return H.degree()


def quartics():
    # Dimension of Q[x] in Q[t]/(N) from powers, without factoring N.
    checks = 0
    for r in (1,2,3):
        for b in (-1,0,1):
            for c in (-1,0,1):
                for lam in (0,2):
                    x = t**4+b*t**3+c*t+2
                    V = t**r+3
                    u = lam*x+V
                    M = x*x-u
                    cols = []
                    z = 1
                    for _ in range(8):
                        poly = sp.Poly(z,t)
                        cols.append([poly.nth(j) for j in range(8)])
                        z = sp.rem(z*x,M,t,domain=sp.QQ)
                    rank = sp.Matrix(cols).rank()
                    if r==2 and b==c==0:
                        assert rank<=4
                        assert inverse(x,u,T*T-t*t)==2
                    else:
                        assert rank>=5
                    checks+=1
    print("quartic subalgebra dimensions checked",checks)


def sextics():
    A,B,C,v = sp.symbols("A B C v")
    delta = A*A-A*B+C
    q = s*s+A*s+delta
    x = s**3+B*s*s+C*s
    assert sp.expand(x-(B-A)*q+(B-A)*delta-s*q)==0
    rem = sp.rem(s*(s+v)**2,q,s)
    assert sp.expand(rem.coeff(s,1)-(v-A)**2+delta)==0
    for a,b,c in [(2,1,7),(0,0,2),(3,2,-3),(-1,4,0)]:
        D = a*a-a*b+c
        p = q.subs({A:a,B:b,C:c})
        assert sp.rem(s*p,p,s)==0
        if D>=0 and isqrt(D)**2==D:
            aff = s*(s+a+isqrt(D))**2
            assert not sp.rem(aff,p,s).has(s)
        else:
            assert sp.Poly(rem.coeff(s,1).subs({A:a,B:b,C:c}),v).is_irreducible
    print("degree-six affine criterion verified symbolically and on four fixtures")


def hidden():
    x = 100*t**4-25*t**2-9
    u = 60+400*t**2-2*x-1
    assert inverse(x,u,T*T-t*t)==2
    assert sp.expand((u+2*x-59)/400)==t*t
    # Rational tests with cancellation of a fixed factor or an input factor.
    P = 10000*s**4-5000*s**3-975*s**2+4
    menu = [(P*(s+3),P*(s+5)),(P,s+1),(s+7,P),(2*s+1,3*s-1)]
    step = 1
    for a,b in menu:
        pair = sp.cancel(a/b).as_numer_denom()
        for h in pair:
            r = abs(int(sp.resultant(P,h,s)))
            if r:
                step *= r//(r & -r)
    for j in (step,3*step,5*step):
        n = int(P.subs(s,j*j))
        for a,b in menu:
            r = sp.Rational(a.subs(s,j*j),b.subs(s,j*j))
            assert all(gcd(int(k),n) in (1,n) for k in r.as_numer_denom())
    print("hidden inverse and reduced rational menu checked")


if __name__=="__main__":
    assert inverse(4*t**2+43*t-30,-4800*t,T-t)==1
    assert inverse(3*t**2+436*t-4368,-6988800*t,T-t)==1
    assert inverse((t-5)**4+(t-5)**2,(t-5)**2,(T-5)**2-(t-5)**2)==2
    print("generic inverse degrees 1, 1, 2 and specialisations verified")
    hidden()
    quartics()
    sextics()
