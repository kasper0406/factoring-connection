"""Exhaustive checks and input-only trials of translated quadratic maps."""
import argparse
from collections import Counter, deque
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, lcm, prod
from random import Random

from flint import fmpz, fmpz_mat
from sympy import divisors, factorint, nextprime, prevprime, primerange, sqrt_mod

from shanks_edge_windows import (binary_representative, faces, linear_part, sample_split_prime,
                                 window_trial)
from shanks_rational_windows import cubic_targets, modular_fraction, primitive_points
from translated_trace import (compatible_denominator_factor, oriented_denominator_factor,
                              oriented_witness, quadratic_window, translated_trace_factor)


def shifts_at(point, m, sign):
    """All reduced shifts of denominator m lifting this point, with no numerator cutoff."""
    v = point.denominator
    answers = set()
    # If the denominators are coprime, the difference has denominator exactly v*m.
    products = (v*m,) if gcd(v,m) == 1 else divisors(lcm(v,m))
    for product in map(int,products):
        for a in map(int,divisors(product)):
            b = product//a
            if gcd(a,b) == 1:
                for x in (Fraction(a,b), Fraction(-a,b)):
                    shift = point-x-sign/x
                    if shift.denominator == m:
                        answers.add(shift)
    return answers


def reference_points(n, primes, target, h):
    return {z for p in primes for z in primitive_points(p,target%p,0,h,h)
            if 1 < gcd(n,z.numerator-target*z.denominator) < n}


def small_checks():
    n, primes, h = 143, (11,13), 13
    total = guaranteed = 0
    for target in (0,1,16,31,77,89,114):
        points = reference_points(n,primes,target,h)
        for m in (1,2,3,4,5,7,8,9,12,15,16,17,18,25,31,72,125):
            for sign in (1,-1):
                eligible = set().union(*(shifts_at(z,m,sign) for z in points))
                for k in (-237,-19,-3,1,5,13,37,181):
                    shift = Fraction(k,m)
                    if shift.denominator != m:
                        continue
                    factor = translated_trace_factor(n,target,h,shift,sign,factorint(m).items())
                    assert factor is None or factor in primes
                    if shift in eligible:
                        guaranteed += 1
                        assert factor in primes, (target,shift,sign)
                    total += 1
    count = 0
    for h in (5,12,29):
        for v in range(1,h+1):
            for u in range(-h,h+1):
                if gcd(u,v) != 1:
                    continue
                m = h+1+(u-h-1)%v
                for sign in (1,-1):
                    z = Fraction(u,v)
                    x = Fraction(m,v)
                    shift = z-x-sign/x
                    assert shift.denominator == m
                    assert oriented_witness(shift,m,1,sign,h) == z
                    count += 1
    print("exhaustive gcd trials",total,"promised",guaranteed,"oriented identities",count,flush=True)


def denominator_checks():
    n,h = 143,13
    checked = promised = 0
    for target in (0,9,43,83,102):
        points = reference_points(n,(11,13),target,h)
        for m in (1,3,4,8,12,15,17,25):
            factors = tuple(factorint(m).items())
            for sign in (1,-1):
                shifts = set().union(*(shifts_at(z,m,sign) for z in points))
                for tau in (1,2,3,5,7,23):
                    residue = (target-tau-sign*pow(tau,-1,n))%n
                    eligible = [t for t in shifts if (t.numerator-m*residue)%n==0]
                    g = compatible_denominator_factor(n,h,tau,sign,factors)
                    assert g in (None,11,13) and (not eligible or g)
                    if eligible:
                        g2 = translated_trace_factor(n,target,h,eligible[0],sign,factors,tau)
                        assert g2 in (11,13)
                        promised += 1
                    checked += 1
    print("denominator-only checks",checked,"promised",promised,flush=True)


def short_walk_check(h):
    # Explicit BFS is fixture validation, with known v. Its state space is not polynomial.
    tested = 0
    longest = 0
    for v in range(2,h+1):
        steps = [(s,inv) for s in (2,3,5,7,11,13) if gcd(s,v)==1 for inv in (False,True)]
        queue, words = deque([1]), {1:(1,1,0)}
        while queue:
            r = queue.popleft()
            c,d,depth = words[r]
            for s,inv in steps:
                t = r*(pow(s,-1,v) if inv else s) % v
                if t not in words:
                    unit = Fraction(c,d)*(Fraction(1,s) if inv else s)
                    words[t] = (*unit.as_integer_ratio(),depth+1)
                    queue.append(t)
        for u,(c,d,length) in words.items():
            longest = max(longest,length)
            # The first coprime generator raised to its order gives a harmless
            # extra loop. Keep the rational word reduced and recompute its actual parts.
            s = steps[0][0]
            order = 1
            while pow(s,order,v) != 1:
                order += 1
            while c*d <= h:
                unit = Fraction(c*s**order,d)
                c,d = unit.as_integer_ratio()
            for sign in (1,-1):
                z,x = Fraction(u,v),Fraction(c,d*v)
                shift = z-x-sign/x
                assert oriented_witness(shift,c,d,sign,h) == z
                tested += 1
    print("signed smooth-word CRT checks",tested,"max shortest length before padding",longest,flush=True)


def distinct_prime_blocks():
    # Exact finite checks. Meet-in-the-middle is reference search, not a
    # polynomial-time method to find a word from the unfactored input.
    blocks = [list(primerange(100+90*j,190+90*j)) for j in range(8)]
    for modulus in (35,143,256,385,1009):
        states = {1}
        for primes in blocks:
            states = {x*r%modulus for x in states for r in primes if gcd(r,modulus)==1}
        assert states=={x for x in range(modulus) if gcd(x,modulus)==1}
    n,v,tau,side = 500131,35,3,38
    modulus = n*v
    residue = 20185454%modulus
    choices = [[r for r in primes if gcd(r,modulus)==1] for primes in blocks]
    left = {prod(word)%modulus:word for word in product(*choices[:4])}
    for word in product(*choices[4:]):
        want = residue*pow(prod(word),-1,modulus)%modulus
        if want in left:
            solution = left[want]+word
            m = prod(solution)
            assert len(set(solution))==8 and m%modulus==residue
            assert oriented_denominator_factor(n,m,1,tau,side) in (647,773)
            print("squarefree block word",solution,"denominator",m,
                  "left residues",len(left),"covered small moduli",5,flush=True)
            return
    raise AssertionError("no block product in the fixture class")


def scale_checks():
    rng = Random(203141)
    for bits in (48,96,160,224):
        half = bits//2
        p = int(nextprime(2**(half-1)+7309))
        q = int(prevprime(2**half-11033))
        n = p*q
        h = isqrt(isqrt(n))
        z = Fraction(rng.randrange(1,h+1), rng.randrange(1,h+1))
        target = (z.numerator*pow(z.denominator,-1,p) % p)+p*rng.randrange(1,q)
        if (target*z.denominator-z.numerator)%q == 0:
            target += p
        # A large supplied prime shift with a known preimage and proper output.
        m = z.numerator+((h-z.numerator)//z.denominator+1)*z.denominator
        while not fmpz(m).is_prime():
            m += z.denominator
        for sign in (1,-1):
            x = Fraction(m,z.denominator)
            shift = z-x-sign/x
            assert shift.denominator == m
            assert translated_trace_factor(n,target,h,shift,sign) in (p,q)
        print("large prime chart",n.bit_length(),"m bits",m.bit_length(),flush=True)
    # Exercise all three normalizations at an intermediate prime denominator.
    m = int(nextprime(h//1024))
    for sign in (1,-1):
        examples = []
        d = 503
        examples.append((Fraction(1,d),1-m*sign*d))
        for c,d,extra in ((1,503,False),(isqrt(h)//2+1,isqrt(h)-9,True)):
            while gcd(c,d) != 1 or d%m == 0:
                d -= 1
            ideal = -Fraction(m*m*c,d)-Fraction(sign*d,c)
            if extra:
                residue = -sign*d*pow(c,-1,m) % m
                k = residue+m*round((ideal-residue)/m)
            else:
                k = round(ideal)
                while k%m == 0 or (k*c+sign*d)%m == 0:
                    k += 1
            examples.append((Fraction(m*c,d),k))
        for x,k in examples:
            shift = Fraction(k,m)
            z = x+sign/x+shift
            assert shift.denominator==m and max(abs(z.numerator),z.denominator) <= h
            target = z.numerator*pow(z.denominator,-1,p)%p
            # Ensure the second prime has no local rational preimage at all.
            while pow(((target-k*pow(m,-1,q))**2-4*sign)%q,(q-1)//2,q) != q-1:
                target += p
            assert translated_trace_factor(n,target,h,shift,sign) in (p,q)
    print("intermediate prime charts",6,"N bits",n.bit_length(),"H/m",h//m,flush=True)
    # A projective quadratic LLL test away from zero and beyond the direct enumeration cutoff.
    n = p*q
    x,y = 152341,18971
    z = Fraction(x,y)
    center = z+Fraction(3,2**24)
    width, height = Fraction(1,32), 20000
    # Q(X,Y)=X^2+BXY+CY^2 has discriminant nonsquare at the unused prime.
    b = 17
    c = (-x*x-b*x*y)*pow(y*y,-1,p) % p
    while pow((b*b-4*c)%q,(q-1)//2,q) != q-1:
        c += p
    found = quadratic_window(n,(c,b,1),center,width,height)
    assert z in found
    print("quadratic LLL",n.bit_length(),"area",width*height,"rational roots",len(found),flush=True)


def compatible_reference(n, point, target, tau, sign, side, decode=False):
    """Construct a compatible chart using the known local output (reference only)."""
    u,v = point.as_integer_ratio()
    ell = gcd(n,u-target*v)
    other = n//ell
    tr = (tau+sign*pow(tau,-1,n))%n
    w = (tr+u*pow(v,-1,other)-target)%other
    disc = sqrt_mod(w*w-4*sign,other)
    if disc is None:
        return False
    local = ((w+int(disc))*pow(2,-1,other))%other
    m = u%v
    modulus = v
    for prime, root in ((ell,tau),(other,local)):
        m += modulus*((v*root-m)*pow(modulus,-1,prime)%prime)
        modulus *= prime
    m += modulus
    x = Fraction(m,v)
    shift = point-x-sign/x
    assert shift.denominator==m and (m*(target-tr)-shift.numerator)%n==0
    assert oriented_witness(shift,m,1,sign,side)==point
    if decode:
        assert oriented_denominator_factor(n,m,1,tau,side) in (ell,other)
    return True


def has_inverse(point, shift, sign):
    discriminant = (point-shift)**2-4*sign
    return (discriminant >= 0 and isqrt(discriminant.numerator)**2==discriminant.numerator
            and isqrt(discriminant.denominator)**2==discriminant.denominator)


def short_compatible(n,residue,height):
    width = (n+height-1)//height
    rows = fmpz_mat([[n*height,0],[residue*height,width]]).lll(
        delta=.99,eta=.51,gram="exact").tolist()
    (a,b),(c,d) = [(int(k)//height,int(m)//width) for k,m in rows]
    shifts = set()
    for i in range(-2,3):
        for j in range(-2,3):
            k,m = i*a+j*c, i*b+j*d
            if m>0 and gcd(m,n)==1:
                shifts.add(Fraction(k,m))
    return sorted(shifts,key=lambda t:(abs(t.numerator)*height+t.denominator*width,t))


def bounded_factors(m,n,small_primes):
    parts, cost = [],1
    for prime in small_primes:
        if m < prime*prime:
            break
        exponent = 0
        while m%prime==0:
            m//=prime
            exponent+=1
        if exponent:
            cost*=1+4*exponent
            parts.append((prime,exponent))
    if m>1:
        if not fmpz(m).is_prime():
            return None
        cost*=5
        parts.append((m,1))
    return parts if cost<=4*n.bit_length() else None


def lattice_trials(n,p,q,targets,side,counts):
    small = list(primerange(2,n.bit_length()**2+1))
    for idx,target in enumerate(targets):
        points = reference_points(n,(p,q),target,side)
        if not points:
            continue
        point = min(points)
        random_tau = Random(3187+n+target)
        for _ in range(16):
            tau = random_tau.randrange(1,n)
            if gcd(tau,n)==1:
                for sign in (1,-1):
                    counts['compatible_tests'] += 1
                    counts['compatible_reference'] += compatible_reference(
                        n,point,target,tau,sign,side)
        for tau in {2,targets[(idx+1)%len(targets)]}:
            if gcd(tau,n)!=1:
                continue
            for sign in (1,-1):
                residue = (target-tau-sign*pow(tau,-1,n))%n
                seen = set()
                for height in (side,isqrt(n),(n+side-1)//side):
                    admitted = False
                    for shift in short_compatible(n,residue,height):
                        if shift in seen:
                            continue
                        seen.add(shift)
                        assert (shift.numerator-residue*shift.denominator)%n==0
                        counts['lattice_shifts'] += 1
                        compatible = any(has_inverse(z,shift,sign) for z in points)
                        counts['lattice_lifts'] += compatible
                        if admitted or shift.denominator*8<side:
                            continue
                        factors = bounded_factors(shift.denominator,n,small)
                        if factors is None:
                            continue
                        # At most the first admissible chart per scale is used by
                        # the blind run. The condition on small denominators is public.
                        admitted = True
                        factor = translated_trace_factor(n,target,side,shift,sign,factors,tau)
                        assert factor in (None,p,q) and (not compatible or factor)
                        counts['lattice_decoded'] += 1
                        counts['lattice_gcds'] += bool(factor)


def large_trials(n,p,q,targets,h,counts):
    for i,target in enumerate(targets):
        tau = targets[(i+1)%len(targets)]
        if gcd(tau,n)!=1:
            continue
        points = reference_points(n,(p,q),target,h)
        if not points:
            continue
        m = int(nextprime(n*h+target))
        for sign in (1,-1):
            desired = (target-tau-sign*pow(tau,-1,n))%n
            compatible = False
            lifted = False
            for z in points:
                # As m>H is prime it occurs on exactly one side of x.
                # The involution lets us put it in the numerator.
                for abs_c in map(int,divisors(z.denominator)):
                    d = z.denominator//abs_c
                    if gcd(abs_c,d)!=1:
                        continue
                    for c in (abs_c,-abs_c):
                        x=Fraction(m*c,d)
                        t=z-x-sign/x
                        if t.denominator==m:
                            lifted=True
                            compatible |= (t.numerator-m*desired)%n==0
            counts['large_denominators']+=1
            counts['large_any_numerator']+=lifted
            counts['large_compatible']+=compatible
            if n.bit_length()<=49:
                g=compatible_denominator_factor(n,h,tau,sign,[(m,1)])
                counts['large_full_searches']+=1
                counts['large_full_gcds']+=bool(g)
                assert g in (None,p,q) and (not compatible or g)
            # The cheapest extraction is also defined on numerator residues near nH.
            if i==0 and sign==1:
                g=oriented_denominator_factor(n,m,1,tau,h)
                counts['large_marked_searches']+=1
                counts['large_marked_gcds']+=bool(g)
                assert g in (None,p,q)
            if not counts['large_constructed_and_decoded']:
                for t0 in range(2,80):
                    if gcd(t0,n)==1 and compatible_reference(n,min(points),target,t0,sign,h,True):
                        counts['large_constructed_and_decoded']+=1
                        break


def native(size, bit_sizes, lattice=False, large=False, baseline=False):
    rng = Random(940999)
    for bits in bit_sizes:
        counts = Counter()
        for _ in range(size):
            low = 1 << (bits//2-1)
            top = 2*low-min(100,low//8)
            p,q = (int(nextprime(rng.randrange(low,top))) for _ in range(2))
            while p==q:
                q = int(nextprime(rng.randrange(low,top)))
            n = p*q
            t = (n**5-3)//2
            aux,root,_ = sample_split_prime(n,t,Random(81173+n))
            a,b,ideal = binary_representative(t,aux,root)
            targets = [modular_fraction(z,n) for _,_,z in cubic_targets(aux,a,b)]
            side = isqrt(2*isqrt(n)+2)+1
            if large:
                large_trials(n,p,q,targets,side,counts)
                continue
            if lattice:
                before = counts['lattice_gcds']
                lattice_trials(n,p,q,targets,side,counts)
                if baseline and counts['lattice_gcds']>before:
                    edge = bool(window_trial(n,list(faces(linear_part(ideal))),isqrt(isqrt(n))))
                    print("lattice gcd comparison",n,"previous edge",edge,flush=True)
                continue
            before = counts['blind_gcds']
            first_gcd = None
            for i,target in enumerate(targets):
                points = reference_points(n,(p,q),target,side)
                counts['targets'] += 1
                counts['nonempty_outputs'] += bool(points)
                counts['outputs'] += len(points)
                # Deterministic fixed, low-bit-dependent and high-bit-dependent prime choices.
                primes = (int(nextprime(side)),int(nextprime(side+target%side)),
                          int(nextprime(side+(target*side)//n)))
                tau = targets[(i+1)%3]
                for name,m in zip(('fixed','low','high'),primes):
                    for sign in (1,-1):
                        shifts = set().union(*(shifts_at(z,m,sign) for z in points))
                        counts[name+'_all_numerators'] += bool(shifts)
                        counts['trial_slots'] += 1
                        # The neighboring cubic class provides a public modular preimage.
                        ks = [target%m or 1]
                        if gcd(tau,n)==1:
                            k = m*(target-tau-sign*pow(tau,-1,n))%n
                            ks.append(k-n if k>n//2 else k)
                        for k in ks:
                            shift = Fraction(k,m)
                            if shift.denominator != m:
                                continue
                            counts['blind_shifts'] += 1
                            compatible = shift in shifts
                            factor = translated_trace_factor(n,target,side,shift,sign)
                            assert factor in (None,p,q) and (not compatible or factor)
                            counts['blind_lifts'] += compatible
                            counts['blind_gcds'] += bool(factor)
                            if factor and first_gcd is None:
                                first_gcd = (target,side,k,m,sign,factor)
                        if shifts:
                            shift = min(shifts, key=lambda z: (abs(z),z))
                            assert translated_trace_factor(n,target,side,shift,sign) in (p,q)
                for point in sorted(points)[:1]:
                    m = side+1+(point.numerator-side-1)%point.denominator
                    x = Fraction(m,point.denominator)
                    shift = point-x-1/x
                    found = oriented_witness(shift,m,1,1,side)
                    assert found==point and gcd(n,found.numerator-target*found.denominator) in (p,q)
                    counts['witness_chosen'] += 1
                    # Factor-known reference only. Select a smooth integer in the
                    # witness-specific progression, then test the public CRT inverse.
                    primes_small = list(primerange(2,side.bit_length()**2+1))
                    for j in range(2048):
                        c = m+j*point.denominator
                        rest = c
                        for prime in primes_small:
                            while rest%prime == 0:
                                rest //= prime
                            if rest == 1:
                                break
                        if rest == 1:
                            x = Fraction(c,point.denominator)
                            shift = point-x-1/x
                            assert oriented_witness(shift,c,1,1,side)==point
                            counts['witness_smooth'] += 1
                            counts['smooth_trials_sum'] += j+1
                            counts['smooth_trials_max'] = max(counts['smooth_trials_max'],j+1)
                            break
            if baseline:
                hit = counts['blind_gcds']>before
                edge = bool(window_trial(n,list(faces(linear_part(ideal))),isqrt(isqrt(n))))
                counts['blind_split_inputs'] += hit
                counts['edge_split_inputs'] += edge
                counts['blind_only_inputs'] += hit and not edge
                if hit and not edge:
                    print('beyond edge fixture',n,first_gcd,flush=True)
        print("native",bits,size,dict(counts),flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--checks',action='store_true')
    ap.add_argument('--lattice',action='store_true')
    ap.add_argument('--baseline',action='store_true')
    ap.add_argument('--large',action='store_true')
    ap.add_argument('--native',type=int,default=0)
    ap.add_argument('--bits',type=int,nargs='+',default=(32,48,64,96))
    args=ap.parse_args()
    if args.checks:
        small_checks()
        denominator_checks()
        short_walk_check(31)
        distinct_prime_blocks()
        scale_checks()
    if args.native:
        native(args.native,args.bits,args.lattice,args.large,args.baseline)
