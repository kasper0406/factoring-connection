# A conic with minimal five-row square dependencies

**12 December 2026. Unconditional construction.** The affine-line argument in the initial research note cannot extend unchanged to conics. Five fixed offsets can give a minimal square dependency and a proper split on infinitely many distinct inputs. The inputs themselves have an explicit polynomial factorisation. This limits the algorithmic implications.

## Construction and splitting

For an integer $w\ge8$ set $s=w^2$ and use

$$
x=(s-5)(s+7),\qquad U=864(s+1),\qquad N=x^2-U.
$$

These points lie on the nonsingular conic $U^2=864^2(x+36)$. In particular $x-\sqrt N=O(w^{-2})$. The following are **signed** sieve rows $R_z=(x+z)^2-N$.

| Offset $z$ | Residual $R_z$ |
|---:|---|
| $0$ | $864(s+1)$ |
| $72$ | $144(s+1)(s+7)$ |
| $-72$ | $-144(s+7)(s-11)$ |
| $-144$ | $-288(s-11)(s+10)$ |
| $54$ | $108s(s+10)$ |

Their product is $B^2$ with

$$
B=746496w(s+1)(s+7)(s-11)(s+10).
$$

Write $A=\prod_z(x+z)$ and define

$$
F_\pm=w^4+20w^2+19\ \pm\ 6w(w^2+7).
$$

Polynomial multiplication and monic division in $\mathbb Z[w]$ give

$$
N=F_-F_+,\qquad F_-\mid A-B,\qquad F_+\mid A+B.
$$

Both factors exceed one. When $N$ is odd and $\gcd(A,N)=1$, no prime of $N$ divides both $A-B$ and $A+B$. Consequently the two gcds with $N$ equal $F_-$ and $F_+$ exactly. A sufficient condition is $\gcd(N,2\cdot3\cdot11\cdot19)=1$. Indeed the five absolute resultants of $N$ with $x+z$ in table order are

$$
2^{24}3^{16},\quad 2^{26}3^{16},\quad 2^{26}3^{16},\quad
2^{24}3^{16}11^2,\quad 2^8 3^{16}11^2 19^2.
$$

A common prime at an integer argument would divide the corresponding resultant. The checker verifies the allowed prime supports by integer determinants.

## How to produce the offsets

Start with $X=(t^2-1)/2$ and $U_0=t$. The unscaled rows are $r_v=vt^2+t+v^2-v$. If distinct rows $v,v'$ vanish together, subtracting them gives $t^2-1=-(v+v')$ and substituting back gives $t=vv'$. Thus adjacent offsets must satisfy

$$
v^2(v')^2+v+v'-1=0.
$$

Starting at $0,1$, take the other root in the neighbour equation each time. This gives $0,1,-1,-2,3/4$. The consecutive shared roots are $0,-1,2,-3/2$. Only the last row has an unmatched root, at $1/6$. Multiplying all five rows gives

$$
\prod_v r_v=\frac{6t-1}{4}\left[t(t+1)(t-2)(t+3/2)\right]^2.
$$

Taking $t=(w^2+1)/6$ makes the leftover factor a square. Scaling $x=72X$, $z=72v$, $U=72^2U_0$ clears denominators. Each row is multiplied by a square. The path of shared factors in the table comes from the four intersections.

## Minimality on an explicit progression

At $w=8$ the four polynomials $s+1,s+7,s-11,s+10$ have respective prime witnesses $13,71,53,37$. Each occurs exactly once in its polynomial and divides neither any other polynomial on that list nor the coefficient factors or $w$. Thus each witness occurs to exponent one in exactly two adjacent rows. Every nonempty proper subset of the five vertices cuts at least one edge of this path. Its product has an odd valuation there, so cannot be a square.

The same argument and the unit condition persist for

$$
w\equiv 8\pmod{2\cdot3\cdot11\cdot19\,(13\cdot71\cdot53\cdot37)^2}.
$$

This proves an infinite family with both minimality and a verified split. The claim concerns minimality among these five rows. It does not exclude other dependencies among offsets outside this set.

## Stronger density statement

Among $8\le w\le W$, only $O(\log W)$ parameters can fail minimality. To see this, fix a nonempty proper subset and choose one edge it cuts. Write its shared polynomial as $h=w^2+b$, where $b\in\{1,7,-11,10\}$. If the product is a square, every prime of odd valuation in $h$ must divide a coefficient or a nonzero difference between two of these four constants. This follows by reducing the other shared polynomials modulo that prime. The factor $w^2$ contributes even valuation. Hence $h=dv^2$ for a member $d$ of a fixed finite set of positive squarefree integers.

For $d=1$, factor $w^2-v^2=-b\ne0$. For $d>1$, the equation $w^2-dv^2=-b$ gives $O(\log W)$ solutions. The algebraic integer $w+v\sqrt d$ generates one of finitely many ideals of fixed absolute norm $|b|$ in the quadratic field. Generators of an ideal differ by a unit. The possible absolute embeddings lie between $\gg 1/W$ and $O(W)$, so geometric spacing of real quadratic units gives the stated bound. Summing over the 30 subsets preserves it.

## What this implies

* For $N\in[X,2X)$ there are $\Theta(X^{1/8})$ distinct inputs in this family with minimal unit splits, since $N(w)$ is eventually strictly increasing of degree eight and the progression has fixed positive density. This is a lower bound for the count of **composite inputs**, with no infinite semiprime assertion.
* The conditional $O_\epsilon(X^{1/4+\epsilon})$ bound from the Vojta argument on pages 4–5 remains consistent. Within a fixed polynomial parametrisation of a parabola where the product reduces to a nonconstant linear polynomial times a square, the parameter must itself come from a quadratic substitution up to fixed scaling. The example realises that loss of density.
* For a supplied $N$, one can invert this fixed degree-eight family by binary search and immediately evaluate $F_\pm$. Its density among all integers goes to zero. This also distinguishes the construction from the [forced-chord study](https://github.com/kasper0406/factoring-connection/blob/026856012f35175b6a5730ac8e74b467272e25d3/experiments/polylog_factoring_2026_11_30/forced-chord-cancellation.md), which asks how cheaply an independent cofactor match can be obtained on supplied inputs.

The [polynomial sign partition](polynomial-splits.md) explains why an infinite family with a global polynomial square and proper unit splits must already encode a factorisation. The [independent input check](sign-checks.txt) inverted the parameterisation on every integer in $[17{,}000{,}000,18{,}000{,}000)$ and found exactly one match. This fixed interval includes the known example and is a consistency check, with no inference about random-input success.

## Checks and next test

Run `python3 check_conic.py` with assertions enabled. No third-party dependencies are needed. The checker proves the polynomial identities by degree-bounded interpolation and monic division, checks six terms of the progression, and tests every nonempty proper subset at each $8\le w\le10007$. All 10,000 parameters passed minimality. The 3,875 odd unit cases all yielded the predicted two gcds.

| $w$ | $x$ | $N$ | Verified prime factors |
|---:|---:|---:|---|
| 8 | 4,189 | 17,491,561 | $1,987\cdot8,803$ |
| 62 | 14,783,989 | 218,566,327,430,041 | $13,420,663\cdot16,285,807$ |
| 160 | 655,411,165 | 429,563,795,184,537,961 | $631,289,299\cdot680,454,739$ |

The six-row Pell example on page 5 of the previous note checks out. Its first four rows form a proper dependency. The affine proof correctly removes such examples, assuming zero rows are excluded and denominator primes are treated separately. The geometric estimate on page 4 requires a fixed offset pattern and the stated Vojta input.

**Next test.** Search for a closed cycle of at least five distinct rational offsets in $v^2(v')^2+K(v+v')-D=0$, arising from $X=(t^2-D)/(2K)$, $U_0=t$. Require distinct intersection roots and square leading product. A closed cycle can avoid the extra quadratic substitution. Check whether the identity gives distinct modular roots and whether the corresponding quartic $N(t)$ already factors over $\mathbb Q$. This tests whether one conic can attain the $X^{1/4}$ scale for minimal useful dependencies.
