"""Reproduce the six positive rows with Python 3.10+ and SymPy."""
from math import gcd, isqrt, prod
import sympy as sp

V = (10400, 11648, 16800, 19968, 13650, 10752)
C = 6988800
START = 1164800


def bucket(w):
    return 3*w*w + 436*w - 4368


def target(w):
    return bucket(w)**2 + C*w


def factors(w):
    return 3*w*w + 676*w + 8112, 3*w*w + 196*w + 2352


def recover(n):
    x = isqrt(n)
    w, rem = divmod(n-x*x, C)
    if rem == 0 and w >= START and x == bucket(w):
        return w
    return None


# Six-step search, independent of the integer specialisation checks below.
r, u, v = sp.symbols("r u v")
k = r**2/(r-1)
h = (k+r)/2
edge = (u*v)**2-2*h*u*v+k*(u+v-1)
c = k*(v-1)/(u*v**2)
d = k*(c-1)/(v*c**2)
f = k*(u-1)/(v*u**2)
e = k*(f-1)/(u*f**2)
err = (u*v-r/(r-1))*edge/((u-1)*(v-1))
assert sp.cancel(u*v*c*d*e*f-r*k-err) == 0
s = sp.Rational(10, 3)
r0 = s**2/(s**2-1)
disc = (k-2*h*u)**2 - 4*k*(u-1)*u**2
assert sp.discriminant(disc.subs(r, r0), u) != 0
seed = {r: r0, u: sp.Rational(25, 21), v: sp.Rational(4, 3)}
assert edge.subs(seed) == 0
assert tuple(8736*i.subs(seed) for i in (u,v,c,d,e,f)) == V
print("Rational cycle product formula, smooth cubic and six offsets verified.")

w = sp.Symbol("w")
x = bucket(w)
n = target(w)
a = prod(x+v for v in V)
rows = [(x+v)**2-n for v in V]
edges = (w+16, 3*w+52, w+28, w+48, w+39, w+21)
coeffs = (20800, 23296, 100800, 119808, 81900, 64512)
for i, row in enumerate(rows):
    assert sp.expand(row-coeffs[i]*edges[i]*edges[(i+1)%6]) == 0
    v, u = V[i-1], V[i]
    assert edges[i].subs(w, -sp.Rational(v*u, C)) == 0
    k = C**2//6
    h = C*436//6
    assert (u*v-h)**2+k*(u+v) == h*h+2*k*4368
b = 175835971584000*prod(edges)
assert sp.expand(prod(rows)-b*b) == 0
assert sp.expand(n-prod(factors(w))) == 0
for sign, f in zip((-1, 1), factors(w)):
    assert sp.gcd(n, a+sign*b, w) == f
    assert sp.rem(a+sign*b, f, w, domain=sp.ZZ) == 0
print("Six edges, square identity and polynomial sign factors verified.")

bad = sorted(map(int, sp.factorint(sp.resultant(n, 2*a, w))))
good = [sum(gcd(p, target(i), 2*prod(bucket(i)+v for v in V)) == 1
            for i in range(p)) for p in bad]
assert sp.Rational(prod(good), prod(bad)) == sp.Rational(45, 299)
print("Resultant primes and unit counts", list(zip(bad, good)))


def minimal(rows):
    # Test every proper nonempty subset by extending one row at a time.
    products = [1]
    for r in rows:
        products += [p*r for p in products]
    return all(isqrt(p)**2 != p for p in products[1:-1])


def inspect(w):
    n = target(w)
    assert recover(n) == w
    roots = [isqrt(n)+v for v in V]
    a = prod(roots)
    if gcd(2*a, n) != 1:
        return False, False
    rows = [r*r-n for r in roots]
    b = isqrt(prod(rows))
    assert b*b == prod(rows)
    f, g = factors(w)
    assert (gcd(a-b, n), gcd(a+b, n)) == (f, g)
    assert 1 < g < f < n and f*g == n
    return True, minimal(rows)


example = 1165223
assert inspect(example) == (True, True)
assert all(sp.isprime(p) for p in factors(example))
assert recover(target(example)-1) is None and recover(target(example)+1) is None
print("Example", example, bucket(example), target(example), factors(example))


def first_at_least(n):
    lo, hi = START, START
    while target(hi) < n:
        hi *= 2
    while lo < hi:
        mid = (lo+hi)//2
        if target(mid) < n:
            lo = mid+1
        else:
            hi = mid
    assert target(lo-1) < n <= target(lo)
    return lo


# Monotonicity exhausts the image within this fixed input interval.
lo, hi = map(first_at_least, (2**84, 2**85))
units = mins = 0
for j in range(lo, hi):
    unit, ok = inspect(j)
    units += unit
    mins += ok
print("[2^84, 2^85): w in", (lo, hi), "upper excluded")
print("Image", hi-lo, "unit splits", units, "minimal unit splits", mins)
