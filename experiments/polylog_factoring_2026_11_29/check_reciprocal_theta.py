"""Dense Fourier, interval-arithmetic and factor-assisted reduction controls."""
from fractions import Fraction
from importlib import import_module
from math import gcd, prod
from random import Random

import numpy as np
from flint import acb, arb, ctx
from sympy import factorint, jacobi_symbol, nextprime

from riemann_group import group, odd_classes, unity_classes
from reciprocal_theta import (PaddedMoment, factor_from_moments, local_mass, outer_prefix, partition_instance,
                              pole_indicator, secant_mass, split_with_order)


def parts(n):
    return [int(p**e) for p,e in factorint(n).items()]


def periodic_reference(a,n,k,step,residues):
    with ctx.workprec(384):
        period = n*step
        value = acb(0)
        for r in residues:
            for j in range(n):
                m = r+step*j
                v = arb(m)/period
                w = arb(2*k).zeta(v)+arb(2*k).zeta(1-v)
                value += acb(arb(2*(a*m*m % n))/n).exp_pi_i()*w/arb(period)**(2*k)
        return value


def gauss():
    checked = 0
    for n in range(3,68,2):
        xs = np.arange(n)
        vals = np.zeros(n,dtype=np.int64)
        table = np.zeros(n)
        for x in range(1,n//2+1):
            j,r = divmod(x*x,n)
            vals[r] += (-1 if j % 2 else 1)*(n-2*x)
        for x in range(n):
            odd = x if x % 2 else x+n
            table[x*x % n] += 1/(n*np.sin(np.pi*odd/(2*n)))**2
        wave = np.fft.ifft(table)*n
        assert abs(wave[0]-1)<1.e-11
        for v in range(n):
            direct = sum(vals*((-1)**xs)*np.exp(2j*np.pi*((v*xs)%n)/n))
            d = gcd(v,n)
            m = n//d
            if m==1:
                predict = 1/d
            else:
                u = -pow(16*(v//d),-1,m) % m
                # W at denominator m via a separate positive spectral table.
                odd = np.arange(1,2*m,2)
                weights = 1/(m*np.sin(np.pi*odd/(2*m)))**2
                w = sum(weights*np.exp(2j*np.pi*((u*odd**2)%m)/m))
                predict = ((1 if m%4==1 else 1j)*int(jacobi_symbol(v//d,m))
                           *m**.5/d*w)
            assert abs(1+2*direct/n-predict)<1.e-9
            if gcd(v,n)==1:
                assert abs(1+2*direct/n) >= (16/np.pi**2-1)*n**.5-1.e-9
            checked += 1
        if n>1:
            roots = unity_classes(parts(n))
            a = (n-1)//2
            assert abs(float(secant_mass(n,a,roots))-n*n*table[4*a*a % n]) < 1.e-7
    print("theta reciprocity, all gcd strata:",checked)


def groups():
    checks = 0
    for d, components, a, n, k, b in (
            (1,[],1,19,1,1), (15,[3,5],4,7,2,2), (9,[9],2,5,3,1),
            (35,[5,7],-11,13,1,3), (77,[7,11],5,17,4,2)):
        rs = odd_classes(d,b,components)
        result = group(a,n,k,2*d,rs,55)
        ref = periodic_reference(a,n,k,2*d,rs)
        assert result.overlaps(ref)
        if d<=15:
            # Directly average d shifted series without supplying any root classes.
            with ctx.workprec(120):
                direct = acb(0)
                for j in range(d):
                    direct += (group(a*d+j*n,n*d,k,bits=60)
                               * acb(arb(-2*j*b*b)/d).exp_pi_i())
                assert (direct/d).overlaps(result)
        checks += 1
    qs = [3**29,5**18,7**12]
    d = prod(qs)
    rs = odd_classes(d,11,qs)
    bits = 2*d.bit_length()+24
    result = group(2,7,1,2*d,rs,bits)
    assert result.overlaps(periodic_reference(2,7,1,2*d,rs))
    print("coherent groups:",checks,"large grid size in bits:",d.bit_length(),
          "requested absolute precision bits:",bits)


def gate():
    scanned = 0
    worst = 1
    for ps in ((37,43), (101,109), (49,103)):
        n = prod(ps)
        h = next(x for x in unity_classes(ps) if x not in (1,n-1))
        grid = np.arange(n)
        mass = 2*(1/np.cos(np.pi*grid/n)**2 + 1/np.cos(np.pi*((grid*h)%n)/n)**2)
        cosh = np.cos(2*np.pi*((grid*h)%n)/n)
        for distortion in (1,2,4,8):
            # Among admissible scores choose the one most adverse to the h harmonic.
            reported = np.where(cosh<0, mass/distortion, mass*distortion)
            g = np.array([pole_indicator(n,x,distortion,lambda _,a: reported[a])
                          for x in range(n)])
            coeffs = np.abs(np.fft.fft(g))/n
            assert coeffs[h] >= .005/distortion
            candidates = np.flatnonzero(coeffs >= .005/distortion)
            assert any(1 < gcd(int(v)-1,n) < n for v in candidates)
            worst = min(worst,distortion*coeffs[h])
            scanned += 1
        if ps in ((37,43),(101,109)):
            recovery = import_module("experiments.polylog_factoring_2026_11_27.quarter_fourier_recovery")
            flags = [pole_indicator(n,a,1,lambda _,i: mass[i]) for a in range(n)]
            d,frequencies = recovery.recover(n,lambda a:flags[a],Random(24),Fraction(1,16),1,
                                             131072,probe_samples=False)
            assert d in ps and (h in frequencies or n-h in frequencies)
    print("two-prime multiplicative controls:", scanned,
          "minimum distortion times fundamental magnitude:",round(worst,5))


def log_reader(pad, n_powers, polarity=0):
    roots = unity_classes([*n_powers, pad.q])
    calls = []
    def read(m,a,k):
        assert m==pad.modulus
        with ctx.workprec(125+2*m.bit_length()):
            near = [abs(m-2*(a*h % m)) for h in roots]
            lower = sum(arb(v)**(-2*k) for v in near)
            log = lower.log()/arb(2).log()
            idx = int(log.mid().floor().unique_fmpz())
            # Each residue's entire mass lies between its nearest term and 4 times it.
            # Three bits of slack cover the small numerical rounding and the tails.
            b = m.bit_length()
            z = idx + (b-3 if (len(calls)+polarity)%2 else 3-b)
            calls.append(a)
            return z
    return read,calls


def decode():
    # Includes balanced, unbalanced, repeated primes, and more than two prime bases.
    tests = [[101,109], [11**4,103], [37,43,47,53], [73,79,83,89,97]]
    p = int(nextprime(2**127+123456))
    q = int(nextprime(2**127+2**125+456789))
    tests.append([p,q])
    for ps in tests:
        n = prod(ps)
        pad = PaddedMoment(n)
        read,calls = log_reader(pad, ps)
        d = pad.split(read)
        assert 1<d<n and n%d==0 and gcd(d,n//d)==1
        print("moment split control:",n.bit_length(),"bits,",len(calls),"readings")
    n = 2**7 * 101**2 * 109 * 127
    def make(pad):
        return log_reader(pad,parts(pad.n),1)[0]
    assert factor_from_moments(n,make) == factorint(n)
    for native_n in (101*109, 11**2*103):
        pad = PaddedMoment(native_n)
        d = pad.split(pad.native_log)
        assert 1<d<native_n and native_n%d==0
        print("unfactored native split:",native_n,d)
    # Independently bound the actual infinite series for a padded query.
    pad = PaddedMoment(101*109)
    a = pad.witness(256)
    rs = odd_classes(pad.modulus,2*a,[101,109,pad.q])
    ref = periodic_reference(0,1,pad.k,2*pad.modulus,rs).real
    read,_ = log_reader(pad,[101,109])
    z = read(pad.modulus,a,pad.k)
    assert abs(ref.log()/arb(2).log()-z)<pad.modulus.bit_length()


def lower_orders():
    ps=[1009,1013,1019]
    pad=PaddedMoment(prod(ps))
    roots=unity_classes([*ps,pad.q])
    calls=[0]
    def first(m,a,k):
        assert k==1
        with ctx.workprec(140):
            mass = sum(1/(arb(abs(m-2*(a*h % m)))/(2*m)).sin_pi()**2 for h in roots)
            t=arb.pi()**2*mass/(4*m*m)
            z=int((t.log()/arb(2).log()).mid().floor().unique_fmpz())
            calls[0]+=1
            return z + (calls[0] % 2)
    d=split_with_order(pad,1,1,len(roots),first)
    assert 1<d<pad.n and pad.n%d==0
    print("fixed first-moment, three-prime control:",calls[0],"reads")
    read,listed=log_reader(pad,ps)
    bits=pad.modulus.bit_length()
    k=(bits+bits.bit_length()-1)//bits.bit_length()
    d=split_with_order(pad,k,bits,len(roots),read)
    assert 1<d<pad.n and pad.n%d==0
    print("sublinear moment control:",k,"at",bits,"modulus bits,",len(listed),"reads")


def gaps():
    cases = 0
    for ws in ([1,1,2], [3,5,9], [1,4,9,10], [2**42+1,2**43+5,7]):
        sums = {0}
        for w in ws:
            sums |= {x+w for x in sums}
        for target in (range(sum(ws)+1) if sum(ws)<100 else sorted(sums|{6,11})):
            n,a,qs,no,precision = partition_instance(ws,target)
            roots = unity_classes([q for _,q in qs])
            val = secant_mass(n,a,roots,120)
            if target in sums:
                assert val > 2**precision*no
            else:
                assert val <= no
            cases += 1
    print("coefficient gap controls on fully factored moduli:",cases)


def numerical_rank():
    checks=0
    for p,q in ((11,17),(37,43),(101,109)):
        n=p*q
        rs=np.arange(1,2*n,2)
        for k in (1,2,4):
            eigen=np.zeros(n)
            with ctx.workprec(100):
                for r in rs:
                    v=arb(int(r))/(2*n)
                    val=(arb(2*k).zeta(v)+arb(2*k).zeta(1-v))/arb(2*n)**(2*k)
                    eigen[r*r % n]+=float(val)
            assert np.count_nonzero(eigen)==(p+1)*(q+1)//4
            for x in (4,16,53,n//4,n):
                count=int(np.sum(eigen>=float(x)**(-2*k)))
                assert x/8 <= count <= 5*x+1
                checks+=1
    print("numerical rank bounds:",checks)


def shifted_rules():
    for p,q in ((101,109),(251,257)):
        n = p*q
        grid = np.arange(n)
        word = np.zeros(n)
        for x in range(1,n//2+1):
            j,r = divmod(x*x,n)
            word[r] += (-1 if j%2 else 1)*(n-2*x)
        nodes = n*np.fft.ifft(word*np.exp(1j*np.pi*grid/n))
        for s in (1,25):
            y = (nodes*np.exp(-1j*s*np.pi*(2*grid+1)/n)).real
            y -= y.mean()
            for offsets in ([0,1,2,3], [0,7,13,27,31]):
                mat = np.stack([np.roll(y,u) for u in offsets])
                cov = mat @ mat.T / n
                smallest = np.linalg.eigvalsh(cov)[0]
                assert smallest > .04*n**3
    print("shifted-rule covariance controls:",8)


def outer():
    for n in (105, 101*109, 49*103):
        ps=parts(n)
        for k in (1,3,n.bit_length()):
            a=3 if n % 3 else 2
            rs=odd_classes(n,a,ps)
            ref=periodic_reference(0,1,k,2*n,rs).real
            lo,hi=outer_prefix(n,a*a,k,max(3,int(n**.5)//8))
            with ctx.workprec(384):
                assert (arb(lo.numerator)/lo.denominator <= ref
                        and ref <= arb(hi.numerator)/hi.denominator)
    n=101*109
    lo,hi=outer_prefix(n,1,n.bit_length(),13)
    inverse = 1/(hi-lo)
    certified_bits = (inverse.numerator//inverse.denominator).bit_length()-1
    print("unfactored outer coefficient controls:",9,"absolute error below 2^-"+str(certified_bits))


def local():
    verified = splits = 0
    n=101*109
    roots=unity_classes([101,109])
    for a in (1,5,7,49,73,99,467,2381):
        for distortion in (32,64,128,256):
            d, val = local_mass(n,a,distortion)
            if d:
                assert d in (101,109)
                splits += 1
            else:
                truth = float(secant_mass(n,a,roots))
                assert truth/distortion <= float(val) <= truth*distortion
                verified += 1
    print("factor-free local returns:",splits,"splits,",verified,"distortion enclosures")


if __name__ == "__main__":
    gauss()
    groups()
    gate()
    decode()
    lower_orders()
    gaps()
    shifted_rules()
    numerical_rank()
    outer()
    local()
