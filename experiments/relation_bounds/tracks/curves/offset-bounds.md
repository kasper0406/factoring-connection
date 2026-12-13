# From small offsets to an explicit exclusion at one input

**12 December 2026. Proposed unconditional bounds under a curve promise.**
The [RSA audit](rsa-audit.md) bounds the height of every equation through
one bucket. The [fixed-degree proof](fixed-degree-recovery.md) gives
an unspecified power of the offset bound for the equation of a polynomial
curve. Here we make this power explicit when enough rows are paired.
In fact the leading part of the equation gives a much stronger test.
It forces a rational approximation with a bounded denominator.

Write $x=\lfloor\sqrt N\rfloor$, $U=x^2-N$, $B=2x$, $S=-2x$ and
$\alpha=U/S\in[0,1]$. A row is $U-iS+i^2$. Set
$H=\max(2,\max_i |i|)$ for the distinct integer offsets.
Unless stated otherwise assume at least five rows and a birational
polynomial parametrisation over $\mathbb Q$ of degree $d$ in $S$ and
degree at most $d$ in $U$, through this bucket. On the parametrisation
the row product is a nonzero constant times a polynomial square with
at most one extra linear factor. A single square value at the bucket
does not imply this identity.

## What the numbers mean

Each entry $h$ certifies **$H>2^h$** for the indicated class. See
[all 28 results](offset-checks.txt) for the dated [input list](rsa-open.txt).
The restrictions in each row apply separately.

| Class | RSA-1024 | RSA-1536 | RSA-2048 |
|---|---:|---:|---:|
| Any parabola under the promise | 40 | 62 | 83 |
| Parabola with minimal nonzero square at the input | 61 | 93 | 124 |
| Parabola with a selected linear row | 124 | 188 | 252 |
| Cubic with every selected row individually squarefree | 40 | 61 | 83 |
| Cubic with three fully paired rows and integral degree drop | 82 | 125 | 168 |
| Cubic with integral degree drop and the node incidences of section 5 | 61 | 92 | 125 |

The fourth row also covers the [off-centre cross](offcentre.md)
by its three fully paired rows with a nonmeeting pair, despite its
tangent row. The explicit cross has integral degree drop too.
These bounds concern the size of the **largest** offset. They give no
exclusion for an arbitrary isolated square dependency outside the
[directly checked window](rsa-audit.md#a-finite-certificate-for-all-subsets)
and no general lower bound on factoring time.

## 1. A denominator bound from two rows

Let $r$ be the leading coefficient of $U(t)$ divided by that of $S(t)$
at degree $d$. The line $U_i=iS-i^2$ drops degree exactly for $i=r$.
The implicit equation, monic in $U$, has the form
$$
F(S,U)=(U-rS)^d+G(S,U),\qquad \deg G\le d-1.
$$
Indeed homogenisation gives a degree-$d$ map without base points,
birational onto its image, with the single point $[1:r:0]$ at infinity.
Equivalently take the norm of $U-U(t)$ over $S(t)=S$.
Birationality makes this the monic implicit equation, and the same
resultant in the other order counts intersections with multiplicities.

Call a row **fully paired** if it has degree $d$ and each root, counted
with multiplicity, lies on another selected row. In particular a repeated
root may record the same partner more than once. Two labels $i,j$ meeting
at a root give $S=i+j$, $U=ij$, and at most two labels can vanish there.
Consequently, with $J_i$ the multiset of $d$ partners,
$$
F(S,U_i)=(i-r)^d\prod_{j\in J_i}(S-i-j).
$$
This follows by taking the resultant of $S-S(t)$ and the row polynomial
in $t$, then comparing the leading coefficient.

If two fully paired rows $i,k$ do not meet on the curve, evaluate at
the intersection of their **lines**, $S=i+k$. This gives
$$
\left(\frac{i-r}{k-r}\right)^d
=\frac{\prod_{j\in J_k}(i-j)}{\prod_{j\in J_i}(k-j)}.
$$
Both products are nonzero integers of size at most $(2H)^d$.
Thus the reduced fraction $u/v=(i-r)/(k-r)$ has
$|u|,|v|\le 2H$. Since $i\ne k$,
$$
r=\frac{vi-uk}{v-u},\qquad \operatorname{den}(r)\le4H .
$$
This bound is independent of degree. A selected degree-dropping row
gives denominator one immediately.

## 2. Interpolation gives two different bounds

Choose $d$ fully paired labels $I$. At fixed $S$, interpolate $G$
in $U$ at $U_i$ for $i\in I$. The denominators are products of
$$
U_i-U_k=(i-k)(S-i-k).
$$
No search over labels is needed for either estimate.

**Direct bucket bound.** Assume $B\ge4H$, and set $A=\max(H,|r|)$.
At the bucket, $|U-U_k|\le2HB$ and $|U_i-U_k|\ge B/2$.
For $G(S,U_i)$ subtract the products with respective factors
$(i-r)(S-i-j)$ and $(i-r)S-i^2$. Each factor has magnitude at most
$3AB$ and the difference has magnitude at most $5AH$.
Telescoping bounds the difference by $5dAH(3AB)^{d-1}$.
Using the $d$ interpolation weights of magnitude at most $(4H)^{d-1}$
and $F(S,U)=0$ yields
$$
B|\alpha-r|^d\le C_d A^d H^d,\qquad C_d=5d^2\,12^{d-1}.
$$
If $|r|\ge H$ then $|\alpha-r|\ge |r|/2$, forcing
$B\le 2^d C_d H^d$. For
$\delta_Q=\min_{1\le q\le Q,\,p\in\mathbb Z}|\alpha-p/q|$
and any proven denominator bound $Q$, both cases therefore imply
$$
\boxed{B\delta_Q^d\le C_d H^{2d}.}
$$
In the large-$r$ case use $\delta_Q\le1/2$. In particular
$C_2=240$ and $C_3=6480$.

**Explicit coefficient bound.** If $|r|\le H$, write $q=\operatorname{den}(r)$
and $D=\prod_{i<k\in I}|i-k|$. Then $q^d D F(-2x,U)$ has integer
coefficients of magnitude at most
$$
q^d D\left(6^d+d\,12^d 3^{d-1}\right)H^{2d}.
$$
For integrality interpolate $F$ itself after subtracting the monic
product $\prod_{i\in I}(U-U_i)$. Clearing $q^dD$ leaves only monic
denominators in $S$ which cancel by monic polynomial division.
On the complex circles $|S|=4H$, $|U|=H^2$, the product is bounded
by $(6H^2)^d$. Each interpolated value is at most $(12H^2)^d$ and
each weight at most $(3H)^{d-1}$. Apply the coefficient estimate on
the circles of radii $2H,H^2$ in $x,U$. This proves the bound.

For instance with $q\le4H$ the primitive height is at most
$28800H^7$ for conics and $23998464H^{12}$ for cubics, using
$D\le(2H)^{d(d-1)/2}$. The [earlier height thresholds](rsa-audit.md#all-curves-up-to-a-height-threshold)
of $2^{203},2^{168}$ for RSA-1024 alone therefore exclude
$H\le2^{26},2^{11}$ respectively under those conditions. The bucket
inequality retains much more information about the leading form.

## 3. Which cubics qualify?

Every simple root outside the one possible unmatched root has another
row through it. If the rows are individually squarefree, at most one
full row can miss a partner. With a selected drop this leaves at least
three fully paired cubics and we use $Q=1$. Otherwise at least four
are fully paired. Five such rows cannot all meet one another by degree.
If there are just four and they all meet one another, each uses its
three roots within that group. The fifth row would have three unmatched
roots. This is impossible. Thus $Q=4H$ works for the squarefree class.

The [paired linear construction](cubic-five.md) has three fully paired
cubics. In the [cross](offcentre.md#1-a-small-normalised-example)
the two node rows and the row joining three other labels are fully
paired. The latter misses one node row, so section 1 applies for
arbitrary rational degree drop in that incidence type. The argument
does not need the congruence restrictions used in the earlier audit.

## 4. Parabolas including tangent rows

For degree two the coordinate $U-rS$ is linear in the parameter by
birationality. Use the [parabola incidence graph](discover-parabola.md#1-why-the-unknown-equation-is-small).
Pair simple roots with simple roots, keeping double roots separate.
At most three offsets are tangent since their discriminant is cubic
in the offset. Distinct simple pairs give a simple graph of maximum
degree two.

**All rows quadratic.** Parity leaves no unmatched simple root, so
the nontangent vertices form cycles and are fully paired. There are
at least two such vertices, hence at least three. Either there is a
nonmeeting pair, giving $Q=4H$, or the entire graph of simple pairs
is one triangle $a,b,c$.

This triangle itself gives a square. Translate by $r$ using
$T=U-rS+r^2$, $S'=S-2r$, and write $S'=AT^2+LT+C$.
For the three relative labels $u=a-r,v=b-r,w=c-r$, the edge points
$(T,S')$ are $(uv,u+v),(vw,v+w),(wu,w+u)$. The two successive
secant slopes are $1/v,1/w$, giving $A=-1/(uvw)$.
Thus the product of the three row leading coefficients is
$(-A)^3uvw=1/(uvw)^2$, and the roots are paired. At the bucket
$T$ is rational, so a nonzero product here is an integer square.
Minimality excludes this case since the support has at least five rows.

For a possibly nonminimal support use one tangent label $e$.
The monic equation through the three triangle points, obtained by
interpolating the affine lower part, is
$$
F=(U-rS)^2+(abc-\sigma_1 r^2)S+
(2\sigma_1r-\sigma_2-r^2)U+\sigma_2r^2-2abcr,
$$
where $\sigma_1=a+b+c$, $\sigma_2=ab+bc+ca$. The discriminant
$D_e(r)$ in $S$ of $F(S,eS-e^2)$ vanishes. Its coefficient of $r^4$ is
$$
L_e=a^2+b^2+c^2-2\sigma_2+2\sigma_1e-3e^2 .
$$
If nonzero this gives $Q=18H^2$ by the rational root theorem.
If zero, use the identity
$$
\operatorname{Res}_e(L_e,D_e(r))=
((a-b)(a-c)(b-c))^2
\prod_{\rm cyclic}\left(4r^2-4(b+c)r-a^2+a(b+c)+3bc\right).
$$
A quadratic factor must vanish, giving $Q=4$. The checker expands
the identity independently of any input.

**A selected linear row.** Now $r$ is that integer label. In the
translated coordinates above write $M=2H$ and $\eta=\delta_1$.
Relative labels have magnitude at most $M$. There is one unmatched
simple incidence. With $n$ rows and $j$ tangents the number of edges
is $n-1-j$. There is a path from the linear row, possibly trivial,
and the other nontrivial components are cycles.

With at least three edges, a cycle or the interior of the path gives
two fully paired quadratics. Apply section 2 with $Q=1$. The remaining
cases also satisfy
$$
B\eta^2\le4096 H^4 .
$$
Indeed, one or two edges must form a path from zero. Let $a$ be its
first neighbour, so $C=a$.

* With one edge there are three distinct tangent labels $e,f,g$.
  Their discriminant polynomial is
  $1-2Lv+(L^2-4AC)v^2+4Av^3$. Thus $|A|\ge1/(4M^3)$
  and $|L|\le3/2$ by its constant and linear coefficients.
* With two edges let the final label be $b$. The point $(ab,a+b)$
  gives $L=1/a-Aab$. At least one tangent $e$ remains. Its equation
  becomes $(a-e+eAa^2b)^2=4e^2Aa^2(a-e)$. If $|A|<1/(8M^4)$,
  divide by $(a-e)^2$. The left side is at least $(7/8)^2$ and the
  right side has magnitude at most $1/2$, impossible.

For clarity suppose $B\eta^2>4096H^4$. Then $|T|\ge B\eta-H^2
\ge B\eta/2$ and $|T|\ge2M^2$. Both cases have $|A|\ge1/(8M^4)$.
Use $|S'-a|\le2B$ and in the two-edge case group the quadratic
term as $AT(T-ab)$. This gives
$|T|^2\le16M^4(2B+2|T|)$, whence $B\eta^2\le192M^4$,
a contradiction. This finishes all parabolic cases.

## 5. A second cubic bound from a node

The [two-component example](nodal-cubic.md) has too few fully paired
rows for section 2. Suppose a cubic has integral $|r|\le H$, a double
point at the meeting of two selected labels $a,b$ and three other
distinct pair points, at least two of which involve $a$ or $b$.
These are exactly the incidence requirements used here. Both the
two-component example and the off-centre cross supply such points.

Centre $(s,v)=(S-a-b,U-ab)$ at the double point. Then
$(v-rs)^3=Q(s,v)$ for some homogeneous quadratic $Q$ by the vanishing
of both first derivatives. Each of the three other points $P_i=(s_i,v_i)$
gives $Q(P_i)=(v_i-rs_i)^3$. Their directions are distinct because
a line through the double point and two other points would be a
component. With $[P,R]$ the determinant of their coordinates we have
$$
Q(P)=\sum_i Q(P_i)\prod_{j\ne i}\frac{[P,P_j]}{[P_i,P_j]} .
$$
The identity follows by evaluating both sides on the three directions.

Use $|s_i|\le4H$, $|v_i|\le2H^2$. For the two points involving node
labels divide out the nonzero integer $s_i$ to use directions $(1,a)$
or $(1,b)$ instead. The corresponding values of $Q$ are then bounded
by $2H(2H)^3=16H^4$ since $Q$ has degree two. For the third point
the bound is $216H^6$. The determinant denominators are nonzero integers.
If $B\eta^3>2^{20}H^8$, both coordinates of the centred bucket $P$
are at most $2B$ in magnitude, and $|v-rs|\ge B\eta-6H^2\ge B\eta/2$.
The numerator determinants are bounded by $4BH$ with the reduced
directions and $12BH^2$ otherwise. Consequently
$$
(B\eta/2)^3\le |Q(P)|\le 3\cdot216\cdot144 B^2H^8 ,
$$
a contradiction. This yields the last column of the output.

## 6. Reproduction and limits

Run `python3 check_offset_bounds.py`. The [checker](check_offset_bounds.py)
finds the largest dyadic $H$ excluded by each stated inequality with
$B\ge4H$, combining applicable cases by taking the minimum.
The right sides grow with $H$ and the left sides never increase.
For the rational gap it brackets $\alpha$ between fractions
$a/b<c/e$ with $bc-ae=1$ and $b,e\le Q<b+e$.
Any fraction strictly between has denominator at least $b+e$ by the
determinant identity. Thus the nearer endpoint gives the exact gap.
It checks both determinant and inequalities, compares with a second
nearest-fraction implementation and tests small caps exhaustively on
a grid. All comparisons use integers or rational numbers.

The symbolic tests reconstruct four curves from the row restrictions
and compare with independent resultants, including a fractional drop
and the repeated node intersection. No large offset window is enumerated.
The first unresolved cases include cubic patterns with too few fully
paired rows and unknown nonintegral drop. A useful next test is to
bound its denominator using tangencies in place of a missing pair.
Two-place curves and accidental square values still require other ideas.
