"""Finite catalogue of rational Montgomery curves with a nontorsion point."""
from fractions import Fraction as F
from math import gcd, lcm
from pathlib import Path
from typing import NamedTuple

NAMES = ("suyama", "suyama11", "suyama9over4", "edwards16")
COUNT = 12


class Curve(NamedTuple):
    a_num: int
    x_num: int
    den: int
    character: int


def curve(a, x, d):
    assert a*a != 4 and x*(x*x+a*x+1) != 0
    scale = lcm(a.denominator, x.denominator)
    return Curve(int(a*scale), int(x*scale), scale, d.numerator*d.denominator)


def suyama(s):
    u, v = s*s-5, 4*s
    a = (v-u)**3*(3*u+v)/(4*u**3*v)-2
    x = (u/v)**3
    return curve(a, x, a*a-4)


def plus(p, q, a2, a4):
    if p is None:
        return q
    if q is None:
        return p
    x, y = p
    z, w = q
    if x == z and y == -w:
        return None
    slope = (3*x*x+2*a2*x+a4)/(2*y) if x==z else (w-y)/(z-x)
    t = slope*slope-a2-x-z
    return t, slope*(x-t)-y


def special_sigmas(kind):
    if kind=="suyama11":
        a2, a4, a6 = -1, -120, 432
        base = F(-6), F(30)
        torsion = [None, (F(-12), F(0)), (F(4), F(0)), (F(9), F(0))]
    else:
        a2, a4, a6 = 0, -5, 0
        base = F(-1), F(2)
        torsion = [None, (F(0), F(0))]
    p = None
    sigmas = set()
    result = []
    js = set()
    while len(result)<COUNT:
        p = plus(p, base, a2, a4)
        for q in torsion:
            v = plus(p, q, a2, a4)
            if v is None:
                continue
            x,y = v
            assert y*y == x**3+a2*x*x+a4*x+a6
            if x==24 and kind=="suyama11":
                continue
            s = 5+120/(x-24) if kind=="suyama11" else x
            if s in (0,1,-1,3,-3,5,-5) or s in sigmas:
                continue
            c = suyama(s)
            j = j_invariant(c)
            if j not in js:
                result.append(c)
                js.add(j)
                sigmas.add(s)
            if len(result)==COUNT:
                break
    return result


def j_invariant(c):
    a2 = F(c.a_num,c.den)**2
    return 256*(a2-3)**3/(a2-4)


def catalogue():
    # First generic sigmas excluding special small sigmas used elsewhere.
    eleven = special_sigmas("suyama11")
    nine = special_sigmas("suyama9over4")
    used = set(map(j_invariant,eleven+nine))
    ordinary = []
    for s in range(12,100):
        c = suyama(F(s))
        if j_invariant(c) not in used:
            ordinary.append(c)
            used.add(j_invariant(c))
        if len(ordinary)==COUNT:
            break
    exceptional = []
    for line in Path(__file__).with_name("edwards_points.txt").read_text().splitlines():
        g,e,x,y = map(F,line.split())
        assert e==(g-1/g)/2 and -x*x+y*y==1-e**4*x*x*y*y
        assert x and x not in (1/e,-1/e) and y!=1
        a, d = -1, -e**4
        mont_a = 2*(a+d)/(a-d)
        mont_b = 4/(a-d)
        mont_x = (1+y)/(1-y)
        assert mont_b*(mont_x/x)**2 == mont_x**3+mont_a*mont_x**2+mont_x
        exceptional.append(curve(mont_a,mont_x,g*(g-1)*(g+1)))
    arms = [ordinary,eleven,nine,exceptional]
    assert all(len(arm)==COUNT for arm in arms)
    assert len({j_invariant(c) for arm in arms for c in arm})==COUNT*len(arms)
    return arms
