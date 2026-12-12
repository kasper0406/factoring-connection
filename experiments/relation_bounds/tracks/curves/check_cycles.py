"""Exact cycle filters over Q(k). Run with assertions enabled and SymPy."""
from sympy import Integer, Poly, cancel, factor, symbols

k = symbols("k")
orders = (5, 6, 7, 8, 9, 10, 12)
x = [None, Integer(0), Integer(1)]
for j in range(2, 7):
    x.append(cancel(-k / x[j]**2 - x[j-1]))

# Independently evaluate division polynomials at T on the monic model
# X=-4u/k, Y=-4y/k, Y^2=X^3+(4/k)X^2+16/k^2.
b6, b8 = 64/k**2, 256/k**3
psi = [0, 1, -8/k, b8, (-8/k)*(-b6**2)]
for m in range(5, 13):
    j = m // 2
    if m % 2:
        value = psi[j+2]*psi[j]**3 - psi[j-1]*psi[j+1]**3
    else:
        value = psi[j]*(psi[j+2]*psi[j-1]**2 - psi[j-2]*psi[j+1]**2)/psi[2]
    psi.append(cancel(value))


def roots(expr):
    return set(Poly(cancel(expr).as_numer_denom()[0], k).ground_roots()) - {0}


survivors = set()
for m in orders:
    i = (m-1)//2
    diff = factor(x[i] - x[m-i])
    assert roots(diff) == roots(psi[m])
    print(m, diff, sorted(roots(diff)))
    survivors.update(roots(diff))
assert survivors == {-1, -Integer(1)/2}

u, y = symbols("u y")
eq = y**2-1-4*u**2*(1-u)/k
Y, Z = (y-1)/2, 2*u-1
assert (eq.subs(k, -1)-4*(Y**2+Y-u**3+u**2)).expand() == 0
assert (eq.subs(k, -Integer(1)/2)-(y**2-Z**3-Z**2+Z)).expand() == 0
print("Division-polynomial roots and changes of variables verified.")
