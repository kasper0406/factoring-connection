"""Independent period enumeration, local prime-power controls and a native forecast."""
from collections import defaultdict
from fractions import Fraction
from math import gcd, lcm, log
from sympy import factorint, primerange, totient

from neighbor_divisors import close_divisors, local_overlap, moment_table, neighbor_forecast


def exact_period(x, radius, two_sided):
    band = range(x+1,2*x+1)
    period = lcm(*range(1,2*x+1))
    sums = defaultdict(lambda: [0,0])
    sumsquares = 0
    shifts = [*range(1,radius+1)]
    if two_sided:
        shifts.extend(-k for k in range(1,radius+1))
    for n in range(period):
        profile = tuple(gcd(n+k,period) for k in shifts)
        value = sum(n%d == 0 for d in band)
        sums[profile][0] += 1
        sums[profile][1] += value
        sumsquares += value*value
    mean = sum(Fraction(1,d) for d in band)
    total = Fraction(sumsquares,period)-mean**2
    captured = sum(Fraction(s*s,number) for number,s in sums.values())/period-mean**2
    if radius == 1 and not two_sided:
        for (m,), (number,s) in sums.items():
            forecast = sum(Fraction(1,int(totient(d))) for d in band if gcd(d,m)==1)
            assert forecast == Fraction(s,number)
    a,b = moment_table(x,radius,two_sided)
    assert abs(float(total)-a) < 1e-12 and abs(float(captured)-b) < 1e-12
    return period


def local_checks():
    checks = 0
    for p,e in ((2,5),(3,4),(5,3),(7,2)):
        m = p**e
        for k in (1,2,3,4,7,10):
            for two in (False,True):
                offsets = [*range(1,k+1)]
                if two:
                    offsets += [-i for i in range(1,k+1)]
                classes = defaultdict(list)
                for n in range(m):
                    classes[tuple(gcd(n+j,m) for j in offsets)].append(n)
                for a in range(1,e+1):
                    for b in range(a,e+1):
                        u,v = local_overlap(p,a,k,two)
                        actual = sum(Fraction(sum(n%p**a == 0 for n in cell)
                                              *sum(n%p**b == 0 for n in cell),len(cell))
                                     for cell in classes.values())/m
                        assert actual == Fraction(u,v*p**(a+b))
                        checks += 1
    return checks


def main():
    assert close_divisors(899,27,30,1)==29
    assert gcd(254,lcm(*range(1,31))) == gcd(482,lcm(*range(1,31))) == 2
    assert [sum(n%d == 0 for d in range(16,31)) for n in (253,481)] == [1,0]
    periods = sum(exact_period(x,k,two) for x in (3,4,5,6) for k in (1,2,3)
                  for two in (True,False))
    print("full-period inputs and local checks:",periods,local_checks())
    for x in (100,1000,10000,100000):
        total,one = moment_table(x,1,False)
        _,many = moment_table(x,5,True)
        print("band edge, variance, fraction captured at +1 and ±1..5:",
              x,round(total,5),round(one/total,5),round(many/total,5))
    x = 3000
    phi = list(range(2*x+1))
    for p in primerange(2,2*x+1):
        for j in range(p,2*x+1,p):
            phi[j] -= phi[j]//p
    for m in (1,x*x+1,2*3*5*1009,65537*1009):
        full = sum(1/phi[d] for d in range(x+1,2*x+1) if gcd(d,m)==1)
        y = 200
        estimate = float(neighbor_forecast(m,y))
        prime_count = len(factorint(m))
        err = (24*(2**prime_count+1)*log(2*x)/x
               +4*log(max(2,m))/(y*log(y)))
        assert abs(estimate-full) <= err
        print("neighbor, exact conditional mean, small-prime forecast:",
              m,round(full,7),round(estimate,7))


if __name__ == "__main__":
    main()
