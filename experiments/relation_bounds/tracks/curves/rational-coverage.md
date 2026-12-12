# How many inputs can rational curves cover?

**12 December 2026. Proposed unconditional bound.** The curve and offsets
may be chosen after seeing the input. This counts the union of possible
inputs, even if finding a suitable curve costs nothing. The assumption is
on the geometry of the whole curve. A square product at one point alone
does not give it.

## Statement

Take $X,H\ge2$, $X\le N<2X$, $x=\lfloor\sqrt N\rfloor$ and mark
the point $[S:U:Z]=[-2x:x^2-N:1]$. For $m\ge5$ distinct integer
offsets $|i|\le H$, write

$$
L_i=U-iS+i^2Z,\qquad L_i(-2x,x^2-N,1)=(x+i)^2-N.
$$

Include $Z$ as one extra line if $m$ is odd, so the total $M$ is even
and at least six. Take the double cover branched over these $M$ lines.
On the affine chart this adjoins a square root of the product of the rows.

Count $N$ for which the marked point lies on an irreducible plane curve
of degree $d\ge2$ having a genus-zero component above it dominating the
curve. Work geometrically over $\mathbb C$ and take genera after
normalisation. With an absolute constant $C$ the count is at most

$$
(2H+1)^{\min(m,3d)}(Cd)^{Cd}
X^{1/(2d)}(\log(2X))^{2d+3}. \tag{1}
$$

For the **union over every support size** $m\ge5$ replace the exponent
of $2H+1$ by $3d$, with no further factor. We even count points where
the row product is not an integer square. Requiring minimality or a
proper gcd can only decrease this count.

* For five rows, degrees $2\le d\le D=o(\log X/\log\log X)$ and
  $H=X^\theta$ with fixed $\theta>0$, the bound summed over degrees is
  $X^{1/4+5\theta+o(1)}$. This saves a power for $\theta<3/20$.
  For example, $H=X^{1/10}$ gives $X^{3/4+o(1)}$. At this width
  a direct union bound over five-tuples at the page 3 rate per tuple
  would give only $X^{1+o(1)}$.
  If only degrees at least three are allowed, replace $1/4$ by $1/6$.
* For **any number of rows** and $H=(\log X)^A$ with fixed $A>0$,
  the same degree range gives $X^{1/4+o(1)}$. The exponent is attained
  already by the [five-cycle](five-cycle.md) on general integers. That
  example has an earlier gcd shortcut. Sharpness with shortcuts excluded
  or on balanced semiprimes is open here.
* In the polylogarithmic window, even $D=\lfloor c_A\log X/\log\log X\rfloor$
  gives a power saving for sufficiently small $c_A>0$. Indeed the extra
  log of the bound beyond $\frac14\log X$ is
  $O_A(D(\log(2D)+\log\log(2X)))$. Thus almost every input needs at
  least this order of degree if such a representation exists at all.
  The same exclusions hold for almost all balanced semiprimes sampled
  uniformly by value. Distinct primes in $[\sqrt X,\sqrt{2X})$ already
  give $\gg X/(\log X)^2$ distinct products by the prime number theorem.

The last conclusion is a lower bound on **representation degree**.
It does not charge time for constructing or evaluating a representation.
In fact the [list bound](../sieve/README.md) already excludes *any*
square dependency for almost all inputs in the polylogarithmic window.
The gain here is the explicit power in the exceptional count for a
geometric class, and the extension to wider windows for five rows.

## 1. Extracting a bounded list of contacts

The base curve is rational by Riemann–Hurwitz. Write its normalisation
map as a triple $P$ of binary forms of degree $d$ without common zero.
On the source projective line, mark the distinct zeros of all the
pullbacks of the $M$ lines. Let $s_a$ be the sum of their multiplicities
at mark $a$ and $u$ the number of marks with $s_a$ odd. The double cover
on the normalisation has branch count $u$ since the denominator $Z^M$
is a square. Thus $u\le2$. Conversely on a rational base, $u=0$ gives
a split cover and $u=2$ a connected genus-zero cover. This includes
the [polynomial case](fixed-degree-recovery.md) and allows arbitrary
numbers of poles, including the two-place case of [finite tests](finite-tests.md).

The lines have no triple intersection. Two finite labels meet at
$[i+j:ij:1]$ and their intersections with infinity are distinct.
Each mark therefore carries one or two labels. Distinct branches at
one singular image point are counted separately on the source.
Give each mark weight $w_a=s_a-1$. Then

$$
\sum_a w_a\ \ge\ \sum_a\lfloor s_a/2\rfloor
=(Md-u)/2\ \ge\ 3d-1 .
$$

We can keep this threshold using at most $3d$ labels. Join two labels
when they occur together at a mark. In a connected component of $v$
labels with $b$ odd marks, the weight is at least
$\lceil(dv-b)/2\rceil$. For $d\ge3$ this is at least $v$. For $d=2$
at most one component can fall short, by at most one, since a deficit
requires both odd marks.

If $M\le3d$ take everything. Otherwise put any deficient component last
and take whole components up to a budget of $3d$ vertices. If the
next component only partly fits, take a connected subtree on the
remaining $k$ vertices. Its $k-1$ edges give distinct marks of weight
at least one, and all earlier components met their full vertex counts.
If the budget fills exactly with whole components, the total deficit is
at most one. This proves the threshold using only marks entirely inside
the selected labels, without assuming connectivity.

Keep positive marks until first reaching $3d-1$. Each contributes at
most $2d-1$, so there are at most $3d-1$ marks, total weight at most
$5d-3$, and total multiplicity at most $8d-4$. Record just the labels
and the one or two labelled orders at each retained mark, leaving the
positions unknown. The finite labels have at most $\min(m,3d)$ slots.
Allowing an optional infinity label, and choosing slots and orders up
to $d$ at each mark, gives at most
$(2H+1)^{\min(m,3d)}(Cd)^{O(d)}$ records. With $3d$ slots the same
list works simultaneously for every $m$.

## 2. One image per irreducible component

Move all retained marks into a finite parameter chart by reparametrising.
For one record take the $3(d+1)$ coefficients of $P(t)$ and the marked
parameters as variables. For each specified order $r$ at $a$ impose
vanishing of derivatives of the indicated line pullback through order
$r-1$ at $a$. These are at most $8d$ equations of total degree at most
$d+1$. Restrict to distinct marks, no base points and birational maps.
These are open conditions. For the last, exclude a homogeneous relation
of degree $d-1$ among the three forms by a matrix rank test, since image
degree times map degree is $d$. Affine Bézout gives at most
$(d+1)^{8d}$ irreducible components. Indeed each successive hypersurface
multiplies the sum of degrees by at most its degree, counting contained
components unchanged. Passing to the open set cannot increase the count.

At a generic point of one such component let $\delta$ be any derivation
of its function field over $\mathbb C$, fixing $t$. Consider

$$
W(t)=\det(P,P',\delta P),\qquad \deg W\le3d-2 .
$$

The potential term of degree $3d-1$ cancels by proportionality of the
first two leading vectors. At each mark $a$ replace $\delta$ in the
last column by $\delta+(\delta a)\partial_t$, which fixes $t-a$ and
leaves the determinant unchanged. Choose constant target coordinates
including the specified one or two independent line forms. In a row
of order $r$ the three entries vanish to orders at least $r,r-1,r$.
Only one entry in a determinant term uses the differentiated middle
column. Hence $W$ vanishes to order at least $w_a$ at each retained
mark. The combined weight forces $W=0$.

The vectors $P,P'$ are independent over the rational function field in
$t$ since the map is nonconstant in characteristic zero. Thus $\delta P$
lies in their span. For the homogeneous implicit equation $F$ normalised
by setting one coefficient to one, Euler's identity and differentiation
in $t$ give $\nabla F(P)\cdot\delta P=0$. Differentiating $F(P)=0$
now gives $(\delta F)(P)=0$. This forces $\delta F$ to be a scalar
multiple of $F$ by degree, and the normalisation forces zero. All
coefficients are constant since all derivations kill them in characteristic
zero. This fixed equation continues to hold on the entire component by
closedness, and every image there has degree $d$. This proves rigidity
even though the retained record need not encode the whole cover.

## 3. Integer points and lines

All marked input points lie in a square of side $B=6\sqrt X$.
[Pila's plane curve theorem, p. 1](https://people.maths.ox.ac.uk/pila/alcurves.pdf)
bounds the integer points on each real absolutely irreducible image by
$(3d)^{4d+8}B^{1/d}(\log B)^{2d+3}$ independently of coefficients.
A curve distinct from its conjugate has at most $d^2$ real points by
Bézout. Each point determines $N=S^2/4-U$. Multiplying by the record
and component bounds proves (1).

Lines cannot supply a minimal nonzero square product of at least five
rows under the same lift hypothesis. On a vertical line $S=s$ the rows
are monic linear in $U$. At most two roots are unpaired, and a pair
of identical rows supplies a square. On $U=\lambda S+\mu$ there is
at most one constant row, at $i=\lambda$, with value $D=\mu+\lambda^2$.
There are at most two unpaired nonconstant rows, so at least two blocks
consisting of a pair or the constant singleton. Two pairs determine the
line by distinct rational intersections. One pair and a constant row
determine it by a rational intersection and rational slope. Thus the
coefficients are rational. Each pair has product
$D(S-i-j)^2$ since $(i-\lambda)(j-\lambda)=D$. Two blocks give a
square on at most four rows, as a rational square of integral value is
an integer square. A zero row is excluded throughout this argument.

## Checks and the outstanding gap

[Exact controls](check_rational_coverage.py) · [Output](coverage-checks.txt).
Exchanging a finite label $a$ with infinity by $z\mapsto K/(z-a)$ on
the labels takes the [conic](five-cycle.md) and [cubic](offcentre.md)
to examples with two and three poles. The checks factor all pullbacks,
test the determinant constraints by linear algebra and enumerate small
component budgets. They test the geometry, without claiming useful
integer splits after the coordinate change.

The [six-line geometry](prior-art.md) is classical. The quantitative
question here concerns a union over growing patterns. No conjecture on
rational points is used. Page 3 of the [baseline](../../relation-bounds.tex)
already bounds **all** square products at any fixed length with positive
offsets up to $X^{o(1)}$ by $X^{1/2+o(1)}$. It counts pairs of rows in
each square-root bucket. A decisive next test is to beat that exponent
for minimal five-row products **outside these images** with offsets up
to $(\log X)^A$. The fixed-pattern conditional argument on page 4
does not provide this uniformity. Higher-genus lifts, isolated values
and algorithms using other representations remain outside (1).
