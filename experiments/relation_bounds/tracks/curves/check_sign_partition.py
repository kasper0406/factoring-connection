"""Independent polynomial gcd and input-first checks. Python 3.10+ and SymPy."""
from math import gcd, prod
import sympy as sp

t = sp.symbols("t")
x = (t**2-5)*(t**2+7)
n = sp.expand(x**2-864*(t**2+1))
offsets = (0, 72, -72, -144, 54)
a = prod(x+z for z in offsets)
b = 746496*t*(t**2+1)*(t**2+7)*(t**2-11)*(t**2+10)
assert sp.expand(prod((x+z)**2-n for z in offsets)-b**2) == 0
fm, fp = (sp.gcd(n, a + s*b, t) for s in (-1, 1))
assert sp.expand(fm*fp - n) == 0
assert sp.degree(fm) == sp.degree(fp) == 4
print("Polynomial sign factors", fm, fp)
irreducible = sp.Poly(t**2+1, t)
assert irreducible.is_irreducible
assert sp.gcd(t**2+1, t**2+2-1, t) == t**2+1
assert sp.gcd(t**2+1, t**2+2+1, t) == 1

def target(w):
    return ((w*w-5)*(w*w+7))**2-864*(w*w+1)

def invert(value):
    # target increases strictly from w=8.
    lo, hi = 8, 8
    while target(hi)<value:
        hi *= 2
    while lo<hi:
        mid=(lo+hi)//2
        if target(mid)<value:
            lo=mid+1
        else:
            hi=mid
    if target(lo)==value:
        return lo
    return None

tested = 0
matches = []
# Exhaust a fixed interval independently of how the witnesses were generated.
for value in range(17_000_000, 18_000_000):
    w = invert(value)
    tested += 1
    if w is None:
        continue
    aa, bb = int(a.subs(t,w)),int(b.subs(t,w))
    assert gcd(2*aa,value)==1
    f,g = int(fm.subs(t,w)),int(fp.subs(t,w))
    assert (f,g)==(gcd(aa-bb,value),gcd(aa+bb,value))
    assert 1 < f < g < value and f*g==value
    matches.append((value,w,f,g))
assert matches==[(17491561,8,1987,8803)]
print("Inputs tested",tested,"matches",matches)
