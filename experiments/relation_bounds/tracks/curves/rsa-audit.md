# Which of the public RSA puzzles fit the constructions?

**Finite, unconditional checks on 12 December 2026.** The
[input file](rsa-open.txt) contains the 28 integers in the
[unsolved section of the RSA numbers list](https://en.wikipedia.org/wiki/RSA_numbers#Unsolved_RSA_numbers)
on that date, with the numeric suffix of each name. RSA-309 and RSA-1024
are distinct, as are RSA-617 and RSA-2048. Write $x=\lfloor\sqrt N\rfloor$
and $U=x^2-N$ throughout. No factorisation or assumption on the number of
prime divisors of $N$ enters the tests.

All 28 have **no square dependency of any size** within the signed rows
$(x+i)^2-N$, $-4096\le i\le4096$. Three explicit infinite subfamilies
also miss all 28 even with unbounded offsets. We give independent height
exclusions for curves through $(x,U)$ below. These statements leave
open other supports, larger coefficients, and other parametrisations.

## A finite certificate for all subsets

For each odd prime avoiding every row, form a binary vector with a 1
at the nonsquare residues and a 0 at the squares. A square subproduct
has zero dot product modulo two with every such vector, by
multiplicativity of the Legendre symbol. Negative entries are reduced
with their signs. The [window checker](check_rsa_window.cpp) reaches
binary rank **8193** on each input, so the common kernel is zero.
It uses trial division to certify the auxiliary primes, tables of
squares to compute each character and binary elimination. A rank
shortfall would be inconclusive. The full rank is a proof.

This covers e.g. the fixed [five-row conic](README.md) and
[hidden square](hidden-square.md). We also checked the product directly
for the [shifted six-cycle](shifted-cycles.md) and the explicit
[connected cubic](offcentre.md#1-a-small-normalised-example), both of
which extend beyond the window.

## All curves up to a height threshold

For total degree $d$ list the $m=\binom{d+2}{2}$ monomials at $(x,U)$
as $(1,v)$. The coefficient vectors of integer polynomials vanishing
there form the row lattice of $[-v^\mathsf T\mid I]$ with $v$ a row.
The [checker](check_rsa.py) reduces this basis and then independently
verifies the kernel equation and determinant $\pm1$ of the last $m-1$
columns. These checks certify the entire lattice whatever the reduction
quality.

Let $D_i$ be the Gram determinant of the first $i$ basis rows, $D_0=1$.
For any nonzero integer combination with last nonzero index $i$,
projection perpendicular to the earlier rows gives squared length at
least $D_i/D_{i-1}$. Therefore its largest absolute coefficient is at
least $\sqrt{\min_i(D_i/D_{i-1})/m}$. The checker compares exact
integers. The [full output](rsa-checks.txt) records exponents $e$ such
that every nonzero equation has height **at least** $2^e$.

| Input | Degree at most 2 | Degree at most 3 |
|---|---:|---:|
| Minimum certified exponent across the list | 183 | 152 |
| RSA-1024 | 203 | 168 |
| RSA-1536 | 305 | 254 |
| RSA-2048 | 407 | 339 |

For rational equations use primitive integer coefficients after clearing
denominators. These are bounds on exact vanishing at a point, independent
of a square relation. They do not exclude low-degree expressions having
a proper gcd with $N$, or give the same bounds on offset size. Compare
[fixed-degree recovery](fixed-degree-recovery.md).

## Local obstructions beyond the window

These tests concern the indicated parametrisations with their stated
bucket identities. They are necessary conditions only.

1. For the [paired linear row](cubic-five.md#1-constructing-the-curves)
   progression, $r\equiv5$ modulo 11 and 29. At each prime the remainder
   fixes $s=2-U/100$. Substitution in
   $2x=25(s^3-5s^2+7s-2)+4(s-1)$ fails at one or both primes on every input.
2. For the [two-component nodal family](nodal-cubic.md#5-derivation-and-infinitely-many-patterns)
   take $z\equiv2$ modulo 29 and 131, integral scale $D$, $C=x+1=-Dtq/2$
   and $C^2-N=D^2(q-1)$. At these primes the data reduce to
   $q=(2448t^2+948t+737)/3185$,
   $t=3992/1343-v^2/87295$ for a variable $v$. Indeed the twist
   $-ak\ell m$ at $z=2$ differs from $-1/87295$ by a unit square at
   both primes. When $C$ is a unit we compare
   $(C^2-N)/C^2$ with $4(q-1)/(tq)^2$. Allow zero as well, since $t$
   of negative valuation gives positive valuation of the ratio. For
   integral $t$ a vanishing denominator is impossible since $D$ is
   integral and $C$ a unit. Only **RSA-360** survives these two tests.
   The argument below excludes it.
3. For the [connected family](offcentre.md#2-how-to-vary-the-example)
   use the infinite subset near the seed at 17, 31 **and 83**, keeping
   the same real sign conditions. Require the displayed rational data
   to reduce to the seed at each prime, including the leading coefficient,
   labels and $h$. This extra congruence is a restriction on the family.
   The twist $d_0$ at the seed is $6(72/5)^2$, a unit at all three.
   With integral $D$ and $x=D(X_0+p)$, if $x$ is a unit the necessary
   residues of $U/x^2$ are
   $$
   \frac{-192(Q-1)}{((u-7)Q+14)^2},\qquad
   Q=(2u^2-9u-3)/20,\quad u=1/6+6v^2.
   $$
   Again allow zero for negative valuation of $u$. At least one prime
   excludes every input. This does not test unrestricted points of the
   elliptic curve.

### The remaining 3-adic check

For RSA-360, $C\equiv4$ and $C^2-N\equiv21\bmod27$. Let $\nu=v_3$,
$b=1+\nu(z)$ and $q=1-kt+a(t^2-1)$. In the nodal formulas
$\nu(a)=2b$, $\nu(k)=b$. To see this, both share the denominator
$(z^2+16)(3z^2+16)^2(9z^2+16)$, a unit, and their numerators are
$576z^2(9z^4-32z^2+256)$ and
$-24z(3z^2-16)(9z^4-416z^2+256)$ respectively.

If $\nu(t)<-b$, then $\nu(q)=2(b+\nu(t))<0$ and
$\nu(D^2(q-1))=2\nu(D)+\nu(q)$ is even, impossible.
Otherwise $q$ is integral. Since $\nu(D^2(q-1))=1$, the scale is a unit
and $q\equiv1\bmod3$. Thus $t$ is a unit by the equation for $C$.
The two terms of $q-1$ now give $\nu(q-1)=b$, so $b=1$.

For unit $z$, substitution gives, modulo 3,
$$
a/9=1,\quad k/3=\ell/3=m=-z,\quad h=-z,\quad d_0/81=z,\qquad d_0=-ak\ell m.
$$
For the cancellation in $h=(k^2-a)/(ak)$ one can use
$$
h=\frac{16z(243z^8-5760z^6+55808z^4-163840z^2+196608)}
{(3z^2-16)(9z^4-416z^2+256)(9z^4-32z^2+256)}.
$$
Now $1\equiv(C^2-N)/3\equiv zt$, hence $t\equiv z$.
But $(t-h)/(d_0/81)$ must be a square and reduces to 2, a contradiction.

## Reproduction

Run in this directory with Python 3.10+, SymPy and GNU C++17.
The Python checks are also part of the main runner. The separate
full-window check uses about 240 MiB and prints one rank per input.
It exits unsuccessfully if the prime budget fails to certify full rank.

```sh
python3 check_rsa.py > /tmp/rsa-checks.txt
diff -u rsa-checks.txt /tmp/rsa-checks.txt
g++ -std=c++17 -O3 check_rsa_window.cpp -o /tmp/rsa-window
python3 check_rsa.py --rows | /tmp/rsa-window
```
