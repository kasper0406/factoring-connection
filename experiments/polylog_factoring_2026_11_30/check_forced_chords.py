"""Exact square certificates from chords of a curve y^2=f(x), with f(0)=N."""
import json
from collections import Counter
from math import gcd, isqrt, prod
from random import Random

from flint import fmpq as Q, fmpq_poly as Poly, fmpz
from bench_cubic_root_choice import input_number

X = Poly([0,1])
SEEDS = (257,263,269,271)


def put(record):
    print(json.dumps(record),flush=True)


def residue(value,n):
    value=Q(value)
    return int(value.p)*pow(int(value.q),-1,n)%n


def regular(values,n):
    return all(gcd(int(Q(x).p)*int(Q(x).q),n)==1 for x in values)


def eligible(f,n):
    disc=f.discriminant()
    if not regular([disc],n):
        return False
    factors=f.factor()[1]
    return len(factors)==1 and factors[0][0].degree()==3


def certify(n,d,t,z,k,*,reciprocals=False):
    """Verify the two full polynomial identities before checking their specialization."""
    r=Q(d)
    s,S=(Q(1,d),Q(1)) if reciprocals else (Q(4*d),Q(2*d))
    t,z,k=map(Q,(t,z,k))
    total=((2*t-r-s)*X+(S*S-t*t))/k
    difference=k*(X-z)
    tangent=(total+difference)/2
    secant=(total-difference)/2
    f=tangent**2+(X-t)**2*(X-z)
    assert f == secant**2+(X-r)*(X-s)*(X-z) and f(0)==n
    assert f(t)==tangent(t)**2 and f(z)==tangent(z)**2==secant(z)**2
    assert (tangent**2-(t-X)**2*(z-X))%f == 0
    assert (secant**2-(r-X)*(s-X)*(z-X))%f == 0
    U=(k*k*z-(S+t)**2)/(2*k)
    V=(k*k*z-(S-t)**2)/(2*k)
    assert U*V==n
    if not regular([k,t,z,S,tangent(0),secant(0)],n):
        return dict(status='nonunit')
    a=residue(tangent(0)*secant(0),n)
    b=residue(t*z*S,n)
    assert (a*a-b*b)%n==0 and gcd(a*b,n)==1
    minus,plus=gcd(a-b,n),gcd(a+b,n)
    assert minus==gcd(residue(V,n),n) and plus==gcd(residue(U,n),n)
    return dict(status='regular', field=eligible(f,n), x=a,y=b,minus=minus,plus=plus,
                U=str(U),V=str(V))


def target_search(n):
    stats=Counter()
    proper=[]
    for d in SEEDS:
        r,s,S=d,4*d,2*d
        for intercept in range(isqrt(n)+1-8,isqrt(n)+1+9):
            for slope in range(-3,4):
                stats['attempts']+=1
                z=Q(intercept**2-n,S*S)
                common=gcd(int(z.p)*int(z.q)*S*intercept,n)
                if common!=1:
                    stats['exceptional_inputs']+=1
                    if common<n:
                        proper.append(dict(kind='input_gcd',factor=common))
                    continue
                secant=slope*X+intercept
                f=secant**2+(X-r)*(X-s)*(X-z)
                disc=f.discriminant()
                divisor=gcd(int(disc.p)*int(disc.q),n)
                if 1<divisor<n:
                    proper.append(dict(kind='discriminant_gcd',factor=divisor))
                if not eligible(f,n):
                    stats['ineligible_cubics']+=1
                    continue
                stats['quartics']+=1
                quartic=(X**2+2*slope*X+r+s)**2+8*intercept*X-4*z*X**2-4*S**2
                for k,_ in quartic.roots():
                    assert k and quartic(k)==0
                    t=(k*k+2*slope*k+r+s)/2
                    cert=certify(n,d,t,z,k)
                    stats['rational_roots']+=1
                    if cert['status']!='regular':
                        stats['nonunit_certificates']+=1
                        continue
                    assert cert['field']
                    stats['regular_certificates']+=1
                    if 1<cert['minus']<n:
                        proper.append(dict(kind='chords',d=d,slope=slope,intercept=intercept,
                                           k=str(k),t=str(t),z=str(z),**cert))
    return dict(stats=dict(stats),proper=proper)


def prescribed_factors(n):
    stats=Counter()
    for d in SEEDS:
        S=2*d
        for k in (1,2,3):
            for lam in (1,2,3,5,7,11):
                U,V=Q(lam),Q(n,lam)
                t=k*(V-U)/(2*S)
                z=((S+t)**2+2*k*U)/(k*k)
                cert=certify(n,d,t,z,k)
                stats['attempts']+=1
                stats[cert['status']]+=1
                if cert['status']=='regular':
                    assert cert['minus']==n and cert['plus']==1
                    stats['eligible_trivial']+=int(cert['field'])
    return dict(stats)


def reverse_controls():
    controls=[]
    for i,d in enumerate(SEEDS):
        S,t,k=2*d,1,1
        p=10003+4000*i
        while True:
            q=p+2*S
            if fmpz(p).is_prime() and fmpz(q).is_prime():
                z=(S+t)**2+2*p
                n=p*q
                cert=certify(n,d,t,z,k)
                if cert['status']=='regular' and cert['field']:
                    assert {cert['plus'],cert['minus']}=={p,q}
                    controls.append(dict(n=n,d=d,t=t,z=z,k=k,**cert))
                    break
            p+=4
    return controls


def close_norm(n,A,B,u,v):
    assert gcd(u,v)==1 and gcd(A,n)==1
    R=A*A-n*B*B
    W=u*u-n*v*v
    Y=-A*(u*u+n*v*v)+2*n*B*u*v
    V=B*(u*u+n*v*v)-2*A*u*v
    g=gcd(gcd(Y,V),W)
    Y,V,W=Y//g,V//g,W//g
    assert Y*Y-n*V*V==R*W*W and gcd(W,n)==1
    assert gcd(g,n)==gcd(u,n)
    divisor=gcd(Y-A*W,n)
    assert divisor==gcd(u,n)==gcd(A*Y-R*W,n)
    return divisor


def batches(n):
    rng=Random(f'conic-batches/{n}')
    stats=Counter()
    for length in (1,2,4,8):
        for _ in range(64):
            A,B=1,0
            norms=[]
            roots=[]
            while len(roots)<length:
                a,b=rng.randrange(1,2*isqrt(n)),rng.randrange(1,5)
                if gcd(a,n)!=1:
                    continue
                roots.append(a)
                norms.append(a*a-n*b*b)
                A,B=A*a+n*B*b,A*b+B*a
            assert A*A-n*B*B==prod(norms) and A%n==prod(roots)%n
            u=rng.randrange(1,n)
            divisor=close_norm(n,A,B,u,1)
            stats['trials']+=1
            stats['proper']+=int(1<divisor<n)
    return dict(stats)


def projective_test(p,q):
    n=p*q
    outcomes=Counter()
    for v in (1,p,q,n):
        for j in range(n//v):
            u=1+v*j
            outcomes[close_norm(n,2,1,u,v)]+=1
    assert outcomes=={1:p*q,p:q,q:p,n:1}
    return dict(n=n,classes=sum(outcomes.values()),proper=outcomes[p]+outcomes[q],
                outcomes=dict(outcomes))


if __name__=='__main__':
    for bits in (20,32,48,64):
        indices=(0,1,2,3,5,6) if bits==20 else range(6)
        for index in indices:
            n=input_number(bits,index,'forced-chord-v1')
            put(dict(kind='target',bits=bits,index=index,n=n,search=target_search(n),
                     prescribed=prescribed_factors(n),batches=batches(n)))
    for row in reverse_controls():
        put(dict(kind='reverse',**row))
    for p,q in ((7,11),(11,19),(19,23),(23,31),(31,43)):
        put(dict(kind='projective',**projective_test(p,q)))
