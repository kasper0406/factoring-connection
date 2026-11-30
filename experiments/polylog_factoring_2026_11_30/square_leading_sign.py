"""Reciprocity weights for f of leading coefficient 31 squared."""

from math import gcd
from gmpy2 import iroot, jacobi

ELL = 31
LEADING = ELL**2


def square_cubic(n):
    if n % 4 != 1 or gcd(n, LEADING) != 1:
        raise ValueError('Requires odd N congruent to 1 modulo 4 and a unit leading coefficient.')
    m = int(iroot(n//LEADING, 3)[0])
    v = n - LEADING*m**3
    c0 = (v+m//2) % m - m//2
    v = (v-c0)//m
    c1 = (v+m//2) % m - m//2
    c2 = (v-c1)//m
    a = (-(3*LEADING*m+c2)-2+4) % 8 - 4
    if (c2+a) % ELL == 0:
        a += 8
    b = (1-(3*LEADING*m*m + 2*c2*m + c1)-a*m+4) % 8 - 4
    c0,c1,c2 = c0-b*m,c1+b-a*m,c2+a
    assert ((LEADING*m+c2)*m+c1)*m+c0 == n
    assert -(3*LEADING*m+c2) % 8 == 2
    assert (3*LEADING*m*m + 2*c2*m + c1) % 8 == 1
    assert 3*LEADING*m + c2 > 0 and 3*LEADING*m*m + 2*c2*m + c1 > 0
    assert c2 % ELL
    return m, [c0,c1,c2,LEADING]


def pole_weight(n,m,c2,a,b,v):
    """Whole contribution at 31; v=v_31(|homogeneous f(a,b)|), possibly zero."""
    assert gcd(n*c2,ELL) == 1 and gcd(a,b) == 1 and v >= 0
    infinity = int(jacobi(c2,ELL) == -1)
    if b % ELL == 0:
        return (v-2)*infinity
    if v == 0:
        return -2*infinity
    root = a * pow(b,-1,ELL) % ELL
    local = int(jacobi(m-root, ELL))
    assert local
    return v*int(local == -1) - 2*infinity
