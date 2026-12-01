"""Certified grouping of arithmetic progressions in a quadratic Fourier series."""
from math import factorial, gcd, prod

from flint import acb, arb, ctx


def unity_classes(powers):
    """CRT sign choices for disclosed, pairwise coprime odd prime powers."""
    d = prod(powers)
    roots = [0]
    for q in powers:
        term = (d//q)*pow(d//q, -1, q)
        roots = [(x+sign*term) % d for x in roots for sign in (1,-1)]
    return roots


def odd_classes(d, witness, powers):
    """Represent the odd m with m²=witness² mod d by classes mod 2d."""
    if prod(powers) != d or gcd(witness,d) != 1:
        raise ValueError("expected factored d and unit square witness")
    residues = [witness*h % d for h in unity_classes(powers)]
    return [r if r % 2 else r+d for r in residues]


def _phase(num, den):
    return acb(arb(2*(num % den))/den).exp_pi_i()


def _box(radius):
    return acb(arb(0, radius), arb(0, radius))


def _heat(x, a, n, step, residues, guard):
    """Compute the Gaussian sum on the selected classes at positive x."""
    value = acb(0)
    scale = x*step**2
    if scale >= 1:
        jmax = 0
        while scale*(2*jmax+1)**2 < 4*(guard+5):
            jmax += 1
        for r in residues:
            for j in range(-jmax,jmax+1):
                m = r+step*j
                value += _phase(a*m*m,n)*(-x*m*m).exp()
        return value + _box(len(residues)*arb(2)**(-guard))
    pi = arb.pi()
    tau = acb(arb(2*(a*step**2 % n))/n, scale/pi)
    for r in residues:
        z = acb(arb(2*a*r*step % n)/n, x*r*step/pi)
        value += _phase(a*r*r,n)*(-x*r*r).exp()*z.modular_theta(tau)[2]
    return value


def group(a, n, k, step=2, residues=(1,), bits=40):
    """Enclose sum exp(2*pi*i*a*m²/n)/|m|^(2k) in nonzero residue classes.

    Inputs describe disjoint nonzero classes mod step. With step=2 and
    residue=1 this evaluates the full odd quadratic series. With classes from
    odd_classes this evaluates an additive character average of d translates.
    """
    if n < 1 or k < 1 or step < 2 or bits < 1:
        raise ValueError("invalid modulus, moment or precision")
    canonical = {r % step for r in residues}
    if 0 in canonical:
        raise ValueError("zero residue would require removing the zero term")
    if not canonical:
        return acb(0)
    centered = [r if 2*r <= step else r-step for r in canonical]
    rate = (bits+k+17)//6
    low = (2*(bits+12)+2*k-2)//(2*k-1)
    high = 2*(bits+k+16).bit_length()+3
    guard = 2*(bits+k+20) + 2*k*(high+2) + 2*(n*step).bit_length()+len(centered).bit_length()
    while True:
        with ctx.workprec(guard+32):
            total = acb(0)
            gamma = factorial(k-1)
            for j in range(-rate*low, rate*high+1):
                t = arb(j)/rate
                total += (k*t).exp()/gamma * _heat(t.exp(), a, n, step, centered, guard)
            answer = total/rate + _box(arb(2)**(-bits-3))
            if (answer.real.rad() < arb(2)**(-bits-1)
                    and answer.imag.rad() < arb(2)**(-bits-1)):
                return answer
        guard *= 2
