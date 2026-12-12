"""Exact identities and independent full-window binary elimination."""
from math import gcd, prod
import sympy as sp

w = sp.Symbol("w")
x = 4*w**2 + 43*w - 30
N = x**2 + 4800*w
V = (120, 80, 75, 96, 150)
F, G = 4*w+3, 4*w**3+83*w**2+340*w+300
A = prod(x+v for v in V)
B = 576000*(w+2)*(4*w+15)*(4*w+5)*(2*w+3)*(w+3)
rows = {i: sp.expand((x+i)**2-N) for i in range(1,151)}
assert sp.expand(F*G-N) == sp.expand(x+60-F*(w+10)) == 0
assert sp.expand(prod(rows[v] for v in V)-B*B) == 0
for f, z in ((F,A-B),(G,A+B)):
    assert sp.rem(z,f,w,domain=sp.ZZ) == 0
primes = sorted(sp.factorint(abs(sp.resultant(N,2*A,w))))
allowed = [sum(gcd(p,int(N.subs(w,i)),int(2*A.subs(w,i))) == 1
               for i in range(p)) for p in primes]
assert sp.Rational(prod(allowed),prod(primes)) == sp.Rational(3,35)
print("cycle unit residues", list(zip(primes,allowed)))

# Factor over Q, independently of the edge equation.
owners = {}
for i, row in rows.items():
    for poly, mult in sp.factor_list(row,w)[1]:
        assert mult == 1
        owners.setdefault(poly, []).append(i)
edges = sorted(tuple(pair) for pair in owners.values() if len(pair)>1)
assert edges == sorted(tuple(sorted((V[j-1],V[j]))) for j in range(5))
print("shared factors", edges)


def eliminate(t):
    base = 4*t*t+43*t-30
    n = base**2+4800*t
    assert base*base < n < (base+1)**2
    pivots, deps = {}, []
    for i in range(1,151):
        a = (base+i)**2-n
        factors = sp.factorint(a)
        assert a == prod(p**e for p,e in factors.items())
        r = {p for p,e in factors.items() if e%2}
        mask = {i}
        while r:
            p = max(r)
            if p not in pivots:
                pivots[p] = r,mask
                break
            primes,used = pivots[p]
            r,mask = r^primes,mask^used
        else:
            deps.append(sorted(mask))
    assert len(pivots)+len(deps) == 150
    print("w",t,"rank",len(pivots),"basis",deps)
    return deps


for t in (637,661,751,1001,10001):
    deps = eliminate(t)
    assert sorted(V) in deps
    assert len(deps) == (2 if t==637 else 1)

t = 661
n, a, b, p, q, base = [int(z.subs(w,t)) for z in (N,A,B,F,G,x)]
assert sp.isprime(p) and sp.isprime(q) and p*q == n
assert gcd(n,2*a) == 1 and (gcd(n,a-b),gcd(n,a+b)) == (p,q)
assert gcd(n,base+60) == p
print("semiprime",n,"cycle gcds",p,q,"offset 60 gcd",gcd(n,base+60))

# The even family has a square outside its six offsets.
y = 3*w**2+436*w-4368
assert sp.expand((y+9600)**2-y**2-6988800*w-(240*w+2880)**2)==0
print("six-cycle singleton at 9600 verified")
