# Infinitely many five-row cubics with no extra fixed row dependency

**12 December 2026. Proposed unconditional result.** The
[fixed-degree recovery argument](fixed-degree-recovery.md) left open whether
a cubic could support a minimal useful dependency on at least five rows.
There are infinitely many such base curves even with the two restrictions
below. The conclusion depends on which operations a shortcut may use.

* Enlarge the five offsets to **any fixed finite set of rational offsets**.
  For all sufficiently large positive integer parameters, the five rows
  give the only nonempty square subproduct. This includes the exclusion of
  a single extra square row. The threshold may depend on the whole set.
* On each curve, any fixed finite list of rational functions in
  $x=\lfloor\sqrt N\rfloor$ and $U=x^2-N$ misses a positive proportion of
  the parameters even when testing both reduced numerator and denominator
  by gcd. The progression of misses can simultaneously make every bucket
  entry $x+i$ in a prescribed fixed integer window a unit modulo $N$.

There is still a shortcut. One square root of an affine function of $U$
recovers the parameter. These examples populate the cubic base of the
**degree-six double cover** in [parameter recovery](parameter-recovery.md).
They leave open the different problem of two irreducible cubic sign factors
on an unlifted cubic. No claim concerns unrestricted factoring complexity.

## Smallest example in the construction

Take $n\ge1$ and put
$$
x=800n^6-1000n^4+358n^2-27,\quad U=200-400n^2,\quad N=x^2-U.
$$
The offsets are $-20,-5,-4,0,4$. For $n=6$ we get $x=36\,041\,661$ and
$$
N=1\,299\,001\,327\,653\,121
=30\,461\,017\cdot42\,644\,713 .
$$
For $n=9$ the factors are $374\,426\,203$ and $468\,031\,747$.
In both cases the factors are prime, all 41 entries at offsets from
$-20$ to $20$ are units and the signed prime-parity matrix has rank 40.
The [checker](check_cubic_five.py) verifies the primes recursively and
performs binary elimination on the actual rows. These are constructed
inputs. There is no assertion of infinitely many semiprimes.

## 1. Constructing the curves

Choose an integer
$$
r\ge5,\qquad r\equiv5\bmod 133980,\qquad
133980=4\cdot3\cdot5\cdot7\cdot11\cdot29 .
$$
The formula works algebraically for a variable $r$. This sufficient
progression handles parity, irreducibility, fixed primes and the local
argument below. Put $w=2n$, $s=w^2$ and set
$$
\begin{aligned}
x(s)&=\big[r^2(s^3-5s^2+7s-2)+(r-1)(s-1)\big]/2,\\
U(s)&=r^2(r-1)(2-s),\qquad M(s)=x(s)^2-U(s),\qquad N=M(4n^2),\\
I&=\{0,1-r,r-1,r(1-r),-r\}.
\end{aligned}
$$
This is a birational cubic graph since $U$ is linear in $s$. For fixed
$r$ and large $n$, $0<-U<2x+1$, so $x$ is the floor square root. Both
coordinates are integral and $x,N$ are odd since $r\equiv1\bmod4$.
Different $r$ give different graphs, for instance by the leading
coefficient $-1/(2r^4(r-1)^3)$ of $x$ as a function of $U$. Even up to
translation and scaling of the offsets there are infinitely many patterns.
The ratio of the distances from zero to $r(1-r)$ and $1-r$ is $r$, and
a single five-point set has only finitely many distance ratios.

**How the pattern arises.** Normalize the offset $1-r$ to one by putting
$k=1-r$, $T=U/k^2$, $X=x/k$. A row at offset $ku$ is $k^2$ times
$T+2uX+u^2$. Two labels $u,v$ meet only at $T=uv$. Choose labels
$0,1,-1,a,b$ and require both $a,b$ to meet each other and both signs
$1,-1$. Viète gives a common root sum $S=ab$ for all full rows. Let
the row at 1 meet 0 as well as $a,b$, forcing $S=a+b$. Thus
$a=r$, $b=r/(r-1)$ works. The last root of the row at $-1$ is $2S$.
The cubic
$$
X=\frac{T^3-ST^2+(S-S^2)T-S^2}{2S^2}
$$
realises these intersections. Substituting $T=S(2-w^2)$ gives precisely
the graph above. The linear row shares a root here. The
[unpaired linear row](cubic-star.md) instead forces a singleton.

**Direct check.** Write $R_i=U+2ix+i^2$ and
$$
a=rs-3r+1,\quad b=rs-2r-1,\quad c=rs-2r+1,\quad d=rs-r-1 .
$$
In the displayed order of $I$, the rows factor as follows.

| Offset | Row |
|---|---|
| $0$ | $-r^2(r-1)(s-2)$ |
| $1-r$ | $-(r-1)(s-2)cd$ |
| $r-1$ | $s(r-1)ab$ |
| $r(1-r)$ | $-r(r-1)(s-1)ad$ |
| $-r$ | $-r(s-1)bc$ |

Their product equals $Y^2$ with
$$
Y=r^2 w(r-1)^2(s-1)(s-2)abcd .
$$
All rows are squarefree in $s$. The only unmatched root is $s=0$.
With $A=\prod_{i\in I}(x+i)$ define
$$
\begin{aligned}
G&=\big[r^2(w^6-3w^4+3w^2-2)+(r-1)(w^2+1)\big]/2,\\
D&=r^2 w(w^2-1)(w^2-2)+(r-1)w .
\end{aligned}
$$
Then $N=(G-D)(G+D)$ and $G\pm D$ divides $A\pm Y$ respectively in
$\mathbb Z[1/2,r,w]$. These are polynomial multiplication and division
identities checked in the script. For large $n$ both factors are integers
greater than one. On $\gcd(2A,N)=1$ they equal the two sign gcds, since
no prime of $N$ can divide both signs.

## 2. Why a fixed window cannot hide another dependency

Fix any finite set of rational offsets containing $I$. We prove uniqueness
up to finitely many $n$ using a local calculation at 29 and
[Siegel's theorem on integral points](https://doi.org/10.1007/s00209-022-03030-7)
as in [the earlier fixed-curve argument](finite-tests.md).
Only the last passage from polynomials to specialisations needs Siegel.

Take a subset with square product for infinitely many positive $n$. We
may toggle all of $I$ (symmetric difference) to remove offset zero,
since its entire five-row product is a square on the lift. Exclude the
finitely many parameters where any row vanishes. It suffices to show
the toggled subset $J$ is empty.

In the product of the rows of $J$ in the variable $s$, at most one
**nonzero** root can have odd multiplicity. Indeed remove square factors
and powers of $s$ that become squares at $s=4n^2$. Two or more distinct
nonzero odd roots would give a squarefree polynomial in $n$ of degree
at least four. After clearing constant denominators by a square, its
square values would give integral points on a smooth affine curve of
positive genus, hence only finitely many. If there is exactly one such
root it is rational by conjugacy. Thus the only possible unpaired roots
are zero and at most one other rational value.

### A finite certificate modulo 29

Every full row $R_i$ for nonzero rational $i$ has three distinct roots.
To see this and control denominators, let $\Delta(j)=\operatorname{disc}_s R_j$.
Modulo 29 we can use $r=5$ and compute it from
$$
R_j=100(2-s)+j(25s^3-125s^2+179s-54)+j^2 .
$$
$\Delta$ has degree six, its leading coefficient is a quadratic nonresidue
modulo 29, and $\Delta/j$ is nonzero at every residue including zero.
The [script](check_cubic_five.py) checks these 29 evaluations. For
$29$-integral $i\ne0$, $\Delta(i)/i$ is a unit. For $i$ of negative
29-adic valuation, $\Delta(i)/i^6$ is a unit with nonsquare residue.
Thus there is no repeated root in either case.

All roots of any selected row must now be rational. A shared root has
$U=ij$ for two labels $i,j$, so is rational, and the possible unpaired
roots were already rational. The discriminant of a split cubic is a
rational square. This excludes every negative-valuation label by the
previous paragraph. A positive-valuation label is also impossible.
Every shared root is 29-integral since $U$ has unit slope and both
labels are integral at 29. Only the one nonzero unpaired root could be
nonintegral. The sum of the three roots is 5, so it too must be integral.
But then the coefficient of $s$ in the monic row would be integral,
whereas dividing the unit linear coefficient by the leading coefficient
$r^2 i$ gives negative valuation.

All selected labels are therefore 29-adic units with three distinct
roots modulo 29. For each such residue $i$ the table gives the required
partner residues $U(s)/i$ at its three roots. It is obtained just by
substitution for $s=0,\ldots,28$. A missing partner is possible only
at an unpaired root.

| Label residue | Required partner residues |
|---|---|
| 2 | 1, 22, 27 |
| 4 | 9, 21, 24 |
| 9 | 4, 24, 25 |
| 15 | 7, 20, 28 |
| 21 | 4, 11, 16 |
| 24 | 4, 9, 25 |
| 25 | 0, 9, 24 |

* Residues 2 and 15 each lack three partners. Residue 21 lacks 11 and
  16, and neither of these missing edges can occur at $s=0$. In fact
  $R_j(0)=(j-(r-1))(j-2r^2)$, with residues 4 and 21. So 21 is
  excluded too.
* A label of residue 25 must lack partner zero, since all labels of $J$
  are units. This consumes the one nonzero unpaired root. A label of
  residue 4 lacks partner 21. If 25 occurs, every label of residue 4
  must therefore have a root at zero and equal $r-1$ exactly.
* If 25 is absent, any label of residue 9 or 24 lacks 25 and uses the
  one nonzero exception. It would also require the other of 9 and 24,
  which needs its own exception. Two different unpaired incidences
  cannot use the same root, since two vanishing rows pair there.
  Only residue 4 remains, which cannot supply its three partners alone.
* If 25 occurs, its other two partners force 9 and 24, which force 4.
  The exact row at $r-1$ forces $r(1-r)$ and $-r$ by the factor table.
  These in turn force $1-r$. There can be only one label of residue
  25 and one of residue 4. Every label of residue 9 or 24 needs its
  own edge to the unique row of residue 4, which has only one root for
  each partner residue. Thus $J=I\setminus\{0\}$.

The last possibility has product $Y^2/U<0$ for large $n$ and so fails.
This proves the assertion for each subset, hence for a fixed finite window.
The argument gives no effective threshold uniform in the window size.

## 3. Rational gcd tests and coverage

The sextic $M(s)$ is irreducible over $\mathbb Q$. In fact $4M$ reduces
to a degree-six irreducible polynomial modulo 11 for $r=5$, hence for
the whole progression. The hidden substitution $s=4n^2$ splits it.
Any fixed rational expression in $x,U$ restricts to a rational function
of $s$. Use the field $\mathbb Q(s)$, write the resulting fraction with
coprime integer polynomials after clearing denominators and discard poles.
Identically undefined expressions give no test.

For clarity use the integral polynomial $P(v)=M(4v)$ at $v=n^2$.
There is no prime dividing every $P(n^2)$. For primes at most 12 the
specialisation $n=6$ gives the same nonzero residues as $r=5$, using
$r\bmod4$ at 2. For $p>12$ not dividing $r$, the polynomial in $n$
has degree 12 with nonzero leading term, so it cannot vanish everywhere.
For $p>12$ dividing $r$ the reduction is $(4n^2-1)^2/4$. In particular
$P$ is primitive.

For a nonzero numerator or denominator polynomial in $v$, either $P$
divides it integrally by Gauss's lemma or its gcd with $N$ divides a
fixed nonzero resultant. At most one entry of a reduced fraction can
contain $P$. Avoid all primes in the finitely many nonzero resultants
by choosing a residue of $n$ with $P(n^2)\ne0$ at each, then applying
CRT. Cancelling common numerical factors cannot remove a prime of $N$
from an entry containing $P$, since the opposite entry is a unit.
Thus all these tests give gcd 1 or $N$. The same construction includes
every $x+i$ in a fixed integer window, since these have degree three
in $v$ and are coprime to $P$. Constant zero is harmless.

The resulting progression has positive density in the parameter.
$N$ eventually increases and has degree 12, so **each** curve supplies
$\Theta(X^{1/12})$ distinct missed inputs in $[X,2X)$. This is a count
on constructed families. It gives no frequency estimate on independent
semiprimes. The inverse
$$
w=\sqrt{2-U/(r^2(r-1))}
$$
makes the cost of the missing operation explicit. Once that root is
allowed, use $G\pm D$ directly. A supplied list of the five rows also
allows the ordinary square-product gcd.

## 4. What the checks exercise

Run **python3 check_cubic_five.py**. The [recorded output](cubic-five-checks.txt)
includes the two semiprimes, a second curve $r=133985$ and an 876-bit
example at $r=5$, $n=3\cdot10^{21}$. The decoder receives only the
last integer. It tries a cubic graph in $U$, uses the
[modular lists and lattice interpolation](fixed-degree-recovery.md)
at 34 primes, and checks both twists $+1,-1$. The candidates are
$U=0,200$. Only the second with twist $-1$ yields a split. The two
factors agree with independent evaluation of the sign gcds. These are
restricted tests of the algorithm, with no assertion of primality for
the large example.

A sharper next question is whether a five-row cubic with a **quadratic**
remainder can defeat recovery by one affine square root. The
[node criterion](parameter-recovery.md#4-a-test-at-degree-six) then
requires two rows through the common point of the two branches. The
linear-remainder family above deliberately keeps that operation cheap.
