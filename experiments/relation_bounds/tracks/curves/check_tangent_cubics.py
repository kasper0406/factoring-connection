"""Exact controls for tangent-cubics.md. Python 3.10+ and SymPy."""
from fractions import Fraction
from itertools import combinations, product
from math import isqrt, prod

import sympy as sp

from check_offset_bounds import gap
from check_rsa import inputs


def pentagon():
    labels = [120,80,75,96,150]
    nodes = set()
    for i,j in combinations(labels,2):
        s,u = i+j,i*j
        if 4800**2*(s-60)+8*u*u-86*4800*u == 0:
            nodes.add(frozenset((i,j)))
    assert nodes == {frozenset((i,labels[h-1])) for h,i in enumerate(labels)}
    print("five-cycle: exactly the five consecutive finite nodes")


def connected_shapes():
    # Allow repeated edges. Generate incidence multisets via residual degrees.
    def enumerate_edges(degrees):
        if not any(degrees):
            yield ()
            return
        i = next(i for i,v in enumerate(degrees) if v)
        for j in range(i+1,len(degrees)):
            if not degrees[j]:
                continue
            rest = list(degrees)
            rest[i] -= 1
            rest[j] -= 1
            for edges in enumerate_edges(rest):
                if (i,j) not in edges or edges.count((i,j)) < 2:
                    yield tuple(sorted(((i,j),)+edges))

    tested = set()
    for drop in (None,1,2):
        full = set(range(5 if drop is None else 4))
        for deg in product([1,3],repeat=len(full)):
            for extra in ([()] if not drop else [(1,)] if drop == 1 else [(0,),(2,)]):
                sizes = deg+extra
                for odd in (range(5) if sum(sizes)%2 else [None]):
                    counts = [v-(i==odd) for i,v in enumerate(sizes)]
                    if min(counts) < 1:
                        continue
                    for edges in set(enumerate_edges(counts)):
                        adj = [{j for e in edges if i in e for j in e if j!=i}
                               for i in range(5)]
                        reached = {0}
                        for _ in range(4):
                            reached |= set.union(*(adj[i] for i in reached))
                        if len(reached) < 5:
                            continue
                        tested.add((drop,odd,edges))
                        anchors = {i for i in full if counts[i]==3}
                        leaves = {i for i in full if counts[i]==1}
                        assert anchors
                        if drop == 1:
                            assert all(any(i not in e for e in edges) for i in anchors)
                            continue
                        if len(anchors)==1:
                            a = next(iter(anchors))
                            assert len(leaves)>=3 and leaves-adj[a]
                        if drop is not None:
                            continue
                        if any(j not in adj[i] for i,j in combinations(anchors,2)):
                            continue
                        if any(len(anchors-adj[i])>=2 for i in leaves):
                            continue
                        if len(anchors)==2:
                            assert len(leaves)>=2 and all(anchors-adj[i] for i in leaves)
                        else:
                            assert len(anchors)==1
    print("connected labelled five-row degree and edge records",len(tested))


def sign_norm(squares):
    # Polynomial in z with roots the signed sums. Pair opposite signs.
    t,z = sp.symbols("t z")
    g = z*z-squares[0]
    for v in squares[1:-1]:
        g = sp.resultant(g.subs(z,z+t),t*t-v,t)
    even = sp.Poly(g,z)
    assert all(power[0]%2==0 for power in even.monoms())
    return sp.expand(sum(c*squares[-1]**(i//2) for (i,),c in even.terms()))


def walk(labels, partners):
    r = sp.Symbol("r")
    L = 2*max(map(abs,partners))

    def weight(i,j):
        return prod(j-k for k in partners[i])

    # Edge transfer multiplies the current value by sqrt(left/right).
    left = [weight(i,j) for i,j in zip(labels,labels[1:])]
    right = [weight(j,i) for i,j in zip(labels,labels[1:])]
    assert all(left+right)
    squares = []
    for z,i in enumerate(labels):
        increment = 1 if z in (0,len(labels)-1) else labels[z+1]-labels[z-1]
        squares.append(prod(left[z:])*prod(right[:z])*increment**2*(i-r)**3)
    poly = sp.Poly(sign_norm(squares),r)
    n = len(labels)-1
    assert not poly.is_zero and poly.degree() <= 3*2**(n-1)
    assert poly.max_norm() <= (n+1)**(2**n)*L**((n+5)*2**(n-1))
    return poly


def walk_tests():
    # Off-centre seed scaled by 5. The tangent at 65 has partner 11.
    paired = {5:[-5,-5,11], -5:[5,5,-10], 65:[11]}
    assert walk([5,65,-5],paired).eval(35) == 0
    # Longer walks test necessary polynomials on formal incidence data only.
    examples = [
        ([1,3,4,2],{1:[2,4,5],2:[1,3,5],3:[2],4:[1]}),
        ([1,3,4,1],{1:[2,2,5],2:[1,1,3],3:[2],4:[2]}),
        ([1,5,3,4,5,1],{1:[2,3,4],3:[1],4:[1],5:[2]})]
    for path,partners in examples:
        g = walk(path,partners)
        assert g.degree() > 0
    # Independent exhaustive signs on small integer squares.
    for n in range(3,7):
        a = list(range(1,n+1))
        expected = prod(a[0]+sum(s*v for s,v in zip(signs,a[1:]))
                        for signs in product([-1,1],repeat=n-1))
        assert sign_norm([v*v for v in a]) == expected
    print("walk lengths 2, 3 and 5, including the off-centre seed, verified")


def nodal_checks():
    b,k,l,m,r,s,v = sp.symbols("b k l m r s v")
    D = k*(k-b)
    z = (k*s-v)/D
    def implicit(neighbours):
        marks = [k+i-b for i in neighbours]
        w = k-r
        A = w**3*sum(marks)-3*w*w*D
        C = 3*w*D**2-w**3*sum(i*j for i,j in combinations(marks,2))
        E = w**3*prod(marks)-D**3
        return (v-r*s)**3-(A*s*s+C*s*z+E*z*z)

    # Fork. Divide the restricted row by its known simple factor.
    f = implicit((0,l,m))
    g = sp.Poly(sp.expand(D**2*f.subs(v,l*s-l*(l-b))),s)
    q,rem = sp.div(g,sp.Poly(s-l-k+b,s),s)
    assert rem.is_zero
    X,Y,Z = q.all_coeffs()
    T = sp.cancel(-(Y**2-4*X*Z)*k**4*(b-k)**2/(D**4*l*l*(b-l)**2*(k-r)**2))
    E = sp.cancel((T-T.xreplace({l:m,m:l}))/(r**2*(b-k)*(l-m)))
    coeffs = sp.Poly(E,r).all_coeffs()
    assert len(coeffs)==3 and abs(int(coeffs[-1].subs({k:1,l:1,m:1})))==6
    assert coeffs[-1] in (6*k*k*l*m,-6*k*k*l*m)
    for j,c in enumerate(coeffs[:2]):
        p = sp.Poly(c,b,k,l,m,domain=sp.ZZ)
        assert p.total_degree()==2+j and sum(map(abs,p.coeffs()))<=32

    # Tail. Evaluate the homogeneous form at the extra lm point.
    w = {s:l+m-b,v:l*m}
    num = l**2*m*(b-l)**2*(b-m)
    den = (-k)*(b-k)*(k-l)
    ratio = prod(s-(k+i-b)*z for i in (0,b,l))/(1-z)
    assert sp.cancel(ratio.subs(w)-num/den)==0

    # When z=0 the cubed ratio no longer determines r.
    tail = implicit((0,b,l))
    pred = (k-r)**2*s**2*((k-r)*(s-(3*k+l-2*b))+3*D)
    assert sp.expand(tail.subs(v,k*s)-pred)==0

    # Chain. Two possible losses of leading term are incompatible.
    X = r**3*(l-b)**2*(l-k)*(b-k)
    Y = (b-r)**3*l*l*(l-m)*k
    Z = b*b*(l-r)**3*k*(b-k)
    G = sp.Poly(sp.cancel(((X+Y-Z)**2-4*X*Y)/l**2),r)
    A,C = G.nth(6),G.nth(5)
    assert G.degree()==6
    for h,size in [(A,88),(C,204)]:
        assert sum(map(abs,sp.Poly(h,b,k,l,m,domain=sp.ZZ).coeffs()))==size
    R = -144*b**4*k**5*l**2*(b-k)**4*(b-l)**4*(k-l)*((b-l)**2+k*(2*b-l))
    assert sp.expand(sp.resultant(A,C,m)-R)==0
    K = -(b-l)**2/(2*b-l)
    M = -(12*b**4-12*b**3*l+4*b**2*l**2-2*b*l**3+l**4)/(l**2*(2*b-l))
    assert sp.cancel(A.subs(k,K)+(b-l)**4*(l-m)*l**2*(m-M)/(2*b-l)**2)==0
    assert sp.cancel(C.subs({k:K,m:M})+24*b**4*(b-l)**4*(3*b*b-3*b*l+l*l)**2/
                     (l*l*(2*b-l)**3))==0
    print("fork difference, tail cube and chain leading coefficients verified")


def threshold(n,multiplier,power):
    x = isqrt(n)
    alpha = Fraction(n-x*x,2*x)
    def excluded(h):
        H = 2**h
        Q = multiplier*(2*H)**power
        return 2*x*gap(alpha,Q)**3 > 2**16*H**7
    low,high = 1,x.bit_length()
    assert excluded(low)
    while high-low>1:
        mid = (low+high)//2
        if excluded(mid):
            low = mid
        else:
            high = mid
    Q = multiplier*(2**(low+1))**power
    assert gap(alpha,Q)==abs(alpha-alpha.limit_denominator(Q))
    return low


if __name__ == "__main__":
    pentagon()
    connected_shapes()
    walk_tests()
    nodal_checks()
    print("RSA | integral | tail | fork | chain")
    for label,n in inputs().items():
        print(label,*(threshold(n,c,d) for c,d in [(1,0),(3,2),(32,3),(204,7)]))
