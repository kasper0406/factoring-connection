"""Symbolic identities, a modular irreducibility test and direct subset checks."""
from math import gcd, isqrt, prod
import sympy as sp

s, w = sp.symbols("s w")
x = 100*s**2-25*s-9
P = 10000*s**4-5000*s**3-975*s**2+4
assert sp.expand((x+1)**2-60-400*s-P) == 0
U = sp.expand(x*x-P)
offsets = (1, 5, 6, 9, 11)
rows = {i: sp.expand((x+i)**2-P) for i in range(1,12)}
A = prod(x+i for i in offsets)
B = 400*w*(10*s+1)*(20*s-1)*(20*s+1)*(20*s+3)
F = [100*w**4+25*w*w+2+sign*(100*w**3+10*w) for sign in (-1,1)]
assert sp.expand((prod(rows[i] for i in offsets)-B**2).subs(s,w*w)) == 0
assert sp.expand(P.subs(s,w*w)-prod(F)) == 0
for f, z in zip(F, (A-B,A+B)):
    assert sp.rem(z.subs(s,w*w),f,w,domain=sp.ZZ) == 0

k, h = sp.Rational(25,2), sp.Rational(55,8)
path = [sp.Rational(i-1,4) for i in offsets]+[sp.Rational(3,2)]
assert all((u*v)**2-2*h*u*v+k*(u+v-1)==0 for u,v in zip(path,path[1:]))
t = path[-2]*path[-1]+25*s
assert sp.expand(4*(t*t-2*h*t-k)/(2*k)-x-1)==0
assert sp.expand(16*t-60-400*s)==0
for i in (7,11):
    rows[i] = sp.exquo(rows[i],s,s)
for i,r in rows.items():
    assert sp.degree(r,s)==1 or sp.discriminant(r,s)!=0
    assert r.subs(s,0)!=0
edges = [(i,j) for i in rows for j in rows
         if i<j and sp.resultant(rows[i],rows[j],s)==0]
assert edges == list(zip(offsets,offsets[1:]))
print("stripped shared edges", edges)

mod = sp.Poly(P,s,modulus=11)
assert mod.degree()==4 and mod.gcd(sp.Poly(s**121-s,s,modulus=11)).degree()==0
print("irreducibility certificate mod 11 passed")


def subsets(j):
    base = 100*j**4-25*j**2-9
    n = (base+1)**2-60-400*j*j
    assert isqrt(n)==base
    assert divmod((base+1)**2-n-60,400)==(j*j,0)
    products = [1]
    for i in range(1,12):
        r = (base+i)**2-n
        products += [v*r for v in products]
    deps = [i for i,value in enumerate(products) if i and isqrt(value)**2==value]
    expected = sum(1 << (i-1) for i in offsets)
    assert expected in deps
    unit = gcd(n,2*prod(base+i for i in range(1,12)))==1
    if unit:
        a = prod(base+i for i in offsets)
        b = isqrt(products[expected])
        assert [gcd(n,a-b),gcd(n,a+b)]==[int(f.subs(w,j)) for f in F]
    return n, unit, len(deps)


n, unit, count = subsets(39)
assert n==53502496630400029 and unit and count==1
assert all(sp.isprime(f.subs(w,39)) for f in F)
print("semiprime", n, [int(f.subs(w,39)) for f in F])
cases = [(j, *subsets(j)) for j in range(2,1001)]
extra = [j for j,n,unit,count in cases if count>1]
print("2..1000 full-window units",sum(unit for j,n,unit,count in cases),
      "extra dependencies at",extra)

# Build one progression without factoring the resultants. Using the full odd
# parts suffices. P itself exercises the identically divisible case.
tests = [x+i for i in range(1,12)]+[x**3+U**2+9, 5*x*U-1, x*x-U]
step = 1
for test in tests:
    value = abs(int(sp.resultant(P,test,s)))
    if not value:
        assert sp.rem(test,P,s,domain=sp.ZZ)==0
        continue
    step *= value//(value & -value)
for j in (step,3*step,5*step):
    base, n = int(x.subs(s,j*j)), int(P.subs(s,j*j))
    assert n%2==1 and isqrt(n)==base
    assert [gcd(n,int(test.subs(s,j*j))) for test in tests]==[1]*13+[n]
print("14-test progression checked at three odd multiples")
