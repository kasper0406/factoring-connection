# Which fifth offsets can be exceptional together?

**13 December 2026. Proposed results, for review.** Fix four distinct
positive integers $A$. For $X\le N<2X$ write $B=\sqrt X$,
$x=\lfloor\sqrt N\rfloor$, $U=x^2-N$, $R_i=(x+i)^2-N$.
Let $\mathcal W(u)$ consist of the inputs where $A\cup\{u\}$ is a
minimal square product, for $u$ a positive integer outside $A$.
Minimality is among the five rows. The
[moving-label average](moving-fifth.md) left open the possibility that
a single prescribed label captures many inputs.

* **All inputs, including isolated values.** For fixed $u\ne v$,
  $|\mathcal W(u)\cap\mathcal W(v)|\le X^{1/4+o(1)}$.
  The exponent is attained. More generally the sum over alternatives
  $v\le H$ with $u$ fixed costs at most $(BH)^{1/2}B^{o(1)}$ for
  $1\le H\le B$. A shared input always has a shorter two-row
  dependency. On units it yields a proper split for fixed offsets and
  sufficiently large $N$.
* **Fixed algebraic curves.** From $A$ alone one can list at most
  **186** possible fifth labels supporting the $X^{1/4}$ scale.
  Outside this list, every fixed finite union of curves in $(x,U)$
  contributes $O(X^{1/6})$ for each fixed fifth label. The algorithm
  below includes a finite test of which candidates actually attain
  the quarter power on a parabola. This part concerns minimal products,
  without requiring a proper split.
* **Conditional extension only.** If the fixed-support confinement
  conclusion of [page 4](../../relation-bounds.tex) holds, the last
  $O(X^{1/6})$ bound extends to all inputs outside the list, for each
  fixed support. It uses the Vojta preprint there. No such assumption
  enters the overlap bound or the explicit examples.

The overlap bound controls the reuse of the **same** inputs. Large
disjoint sets at individual labels remain possible under this argument.

## 1. Two completions force a small set of squarefree kernels

Take $N\in\mathcal W(u)$ and require only that $A\cup\{v\}$ also
give a square product, with $v\notin A\cup\{u\}$. Cancellation gives
$R_u R_v=\square$. Write $R_u=d m^2$ with $d$ positive squarefree.
For every prime $p\mid d$, some $i\in A$ has $p\mid R_i$ by parity,
and $p\mid R_v$ as well. Consequently

$$
d\ \mid\ (v-u)\prod_{i\in A}(u-i)(v-i).
$$

Indeed if $p$ divides neither $u-i$ nor $v-u$, subtract the rows to
obtain $2x+u+i\equiv2x+u+v\equiv0\bmod p$, so $p\mid v-i$.
The integer on the right is nonzero. This includes primes dividing
label differences and requires no genericity assumptions.

For a fixed $v\le B$, there are $B^{o(1)}$ choices for $d$, and
$m\ll_{u}\sqrt B$. For each $R_u=r$ the [fixed-row norm argument](moving-fifth.md#2-two-counting-facts)
gives at most $B^{o(1)}$ inputs, proving the fixed-pair bound.

For the sum over $v\le H$, split at $m=T$. Values $m\le T$ cost
$HT B^{o(1)}$. For $m>T$, forgetting $d$ leaves
$O_u(\sum_{m>T}B/m^2)=O_u(B/T)$ possible $r$. For each resulting
input there are only $B^{o(1)}$ choices of $v$ since
$(x+v)^2-dw^2=N$ and the [same norm estimate](moving-fifth.md#2-two-counting-facts)
applies. Take $T=\sqrt{B/H}$. In particular for any fixed
$\epsilon>0$, a prescribed label with $B^{1-o(1)}$ inputs would
have no alternative completion up to $B^{1-\epsilon}$ on all but a
vanishing fraction of them.

### A shorter split and a bound on multiplicity

Write $M=(x+u)(x+v)-N$ and $Y=\sqrt{R_uR_v}$. Then

$$
M^2-Y^2=N(u-v)^2.
$$

For fixed labels and large inputs, $0<M-Y<M+Y<N$ by positivity and
$M=O_{u,v}(\sqrt N)$. Thus both factors have a proper gcd with $N$.
This also works for positive offsets $o(\sqrt N)$ uniformly.

For odd $N$ suppose all selected $x+i$ are units modulo $N$. The
five-row quotient of the square root by the product of the $x+i$
is a square root of unity modulo $N$, considered up to sign.
Two completions have distinct sign classes. Multiplying their
quotients cancels the four common factors because
$R_i\equiv(x+i)^2\bmod N$, leaving the two-row quotient, which
cannot be $\pm1$ by the strict inequalities above. By CRT there are
at most $2^{\omega(N)-1}$ unit completions in such a window, where
$\omega$ counts distinct prime divisors. For an odd semiprime with
distinct prime factors, two unit completions force exactly one
trivial and one proper five-row split.

## 2. Why only parabolas matter above the sixth power on fixed curves

Use the [lift and integral-point reduction](finite-tests.md#1-lift-before-parametrising)
on a fixed curve. That reduction up to the degree count only needs
minimality, not the subsequent unit or gcd tests. Briefly, adjoining
the square root and using [Siegel's theorem](https://doi.org/10.1007/s00209-022-03030-7)
leaves finitely many points, two-place families with $O(\log X)$
points, and finitely many polynomial parametrisations over $\mathbb Q$
at integral arguments. Lines are covered by the
[page 5 argument](../../relation-bounds.tex). On a nonlinear image
$d=\deg x\ge2$, $\deg U\le d$ and there are $O(X^{1/(2d)})$ parameters.
Only $d=2$ can exceed the stated sixth power.

Cancel the quadratic leading term of $U$ by writing
$t=U+2zx+z^2$, $X_0=x+z$. Here $z\in\mathbb Q\cap[0,1]$ since
$-2x\le U\le0$ along an unbounded sequence. The new parameter $t$
is linear by nonlinearity. Complete the notation with

$$
X_0=\frac{t^2-Ht-Ks}{2K},\quad K>0,\quad
N=X_0^2-t,\quad R_v=t+2vX_0+v^2,
$$

where $v$ now denotes an original label minus $z$ and $H$ now denotes
a rational coefficient. One zero shifted label would give total product
degree nine, impossible for a polynomial square. Thus every $v>0$.

A simple root of a row must be shared with exactly one other simple
row. Two rows $v,w$ can meet only at $t=vw$, $X_0=-(v+w)/2$.
At most two rows pass through any point. The simple-root rows therefore
form disjoint cycles of length at least three. Repeated-root rows,
called tangent rows below, have

$$
(K-Hv)^2-4K v^2(v-s)=0. \tag{1}
$$

There are at most three by degree. At a cycle vertex $v$ with
neighbours $w,y$, Viète gives

$$
v^2(w+y)=Hv-K,\qquad v^2wy=K(v-s). \tag{2}
$$

On a triangle $vwy/K=1-s/v$ is independent of the vertex, so $s=0$
and $vwy=K$. The triangle's leading coefficient is $1/K^2$ and its
product is already a square. This violates minimality. Only a five-cycle
or a four-cycle and one tangent remain. These calculations include
singular discriminant cubics and use no torsion assumption. Compare
[cycle shortcuts](cycle-shortcuts.md) and the
[classical six-line geometry](prior-art.md).

## 3. A finite completion algorithm

In the following formulae the named known labels are linear polynomials
in $z$, each equal to its given integer minus $z$. Solve only for rational
$z$ in $[0,1]$ and reject zero shifted labels and vanishing denominators.

**Five-cycle.** Order the known path $a,b,c,d$ up to reversal (12 ways).
The first equation of (2) gives

$$
H=\frac{b^2(a+c)-c^2(b+d)}{b-c},\qquad K=Hb-b^2(a+c).
$$

The missing label must equal both $(Ha-K)/a^2-b$ and
$(Hd-K)/d^2-c$. Clear denominators. The resulting polynomial has
degree at most six since $b-c$ is constant. It is nonzero, as at
$a=0$ one has $K=-bc^2d/(b-c)\ne0$ and the cleared equation has
a nonzero term $-Kd^2$. Recover $s=a+b+(a^2b^2-Hab)/K$ from the
edge $a,b$. This costs at most $12\cdot6$ candidates.

**Four-cycle.** Put the cycle in order $a,b,c,d$ with opposite sums
$P=a+c$, $Q=b+d$. Applying (2) at opposite vertices gives

$$
s=ac/P=bd/Q,\qquad K=sPQ,\qquad H=PQ.
$$

Indeed equality of $(a-s)/a^2$ and $(c-s)/c^2$ gives the first relation,
and the product and sum equations then give $K,H$. At a tangent $f$,
(1) reduces to

$$
(s-f)\big(H(s-f)+4s f^2\big)=0. \tag{3}
$$

* If the missing row is tangent, try the three pairings of opposite
  vertices. The equation $acQ-bdP=0$ has degree at most two by
  cancellation of the cubic terms, and is nonzero at $a=0$.
  Equation (3) gives at most three completions per root.
* If the missing row is in the cycle, pick the known tangent $f$
  and the middle $b$ of the remaining path $a,b,c$ (12 ways).
  Then $d=sb/(b-s)$, $Q=b^2/(b-s)$. Substitution in (3) gives either
  $fP-ac=0$ or
  $b^2P^2(fP-ac)-4ac f^2(bP-ac)=0$.
  The degrees are at most two and six respectively. Both polynomials
  are nonzero at $a=0$. Each root determines at most one missing label.

Thus $12\cdot6+3\cdot2\cdot3+12\cdot8=186$ is a conservative bound.
Add $z$ back, require a distinct positive integer, and check the proposed
quadratic rows directly. Require their product to be a square in
$\mathbb Q[t]$ and no proper nonempty subproduct to be one.

**Integrality and sufficiency.** For each survivor write $z=p/q$
in lowest terms, $e=\gcd(2,q)$, $q'=q/e$. The identity
$q(t-z^2)=qU+2px$ forces $t=z^2+en/q$ with $n$ integral.
Then $U$ is integral for integral $x$ exactly when
$x\equiv b n\bmod q'$ with $b$ inverse to $2p/e$ modulo $q'$
(take $b=0$ for $q'=1$). Thus require $(X_0(t)-z-bn)/q'$ integral.
Clearing its coefficient denominator gives a single quadratic congruence.
The checker tests each prime power. A simple root lifts, while at
a multiple root $r$ modulo a prime $\ell$ we substitute $r+\ell m$
and divide by $\ell$, decreasing the exponent. CRT then decides existence.
One successful class gives an infinite progression. At $z=0$ use its negative tail, at
$z=1$ its positive tail, and otherwise either tail, so eventually
$-2x\le U\le0$. The quartic $N$ is eventually strictly monotone on
that tail and contributes $\Theta(X^{1/4})$ inputs per dyadic interval.

Proper subproducts containing only part of a cycle have at least two
distinct unpaired rational linear factors from the cycle cut. After
clearing constants, square values force each of two such factors into
finitely many square classes by their pairwise determinants. Eliminating
the parameter gives $O(1+\log X)$ possibilities by the fixed norm
argument. Subproducts with no cut are constant times a polynomial
square, already excluded when the constant is square. This proves
minimality off a negligible set. The finite list after integrality
testing therefore identifies exactly the completions attaining this
scale on a fixed parabola.

## 4. A sharp overlap with two different completions

Take $A=\{195,234,780,2340\}$. In cycle order use $780,2340,234,195$.
Here $z=0$, $s=180$, $H=2570490$, $K=462688200$.
The two admissible tangent labels are $180$ and $3380$.
For integers $w\ge7600$ set

$$
x=4w^2+169w-90,\qquad N=x^2+60840w
=(w^2+52w+36)(16w^2+520w+225).
$$

The bucket inequality follows from $60840w<2x+1$. The rows are

| Offset | Residual |
|---:|---|
| 780 | $3120(w+30)(2w+5)$ |
| 2340 | $18720(w+9)(w+30)$ |
| 234 | $468(w+9)(4w+3)$ |
| 195 | $195(2w+5)(4w+3)$ |
| 180 | $1440w^2$ |
| 3380 | $27040(w+20)^2$ |

Both tangent rows have constant square class 10, as does the four-cycle
product. Thus either completion works, and the cut argument above
gives simultaneous minimality except at $O(1+\log X)$ parameters.
This proves the claimed sharp exponent for the intersection.

At $w=7801$, $N=59898002389919329=61261289\cdot977746361$ is a
semiprime. With the positive square root, the gcd of the product of
$x+i$ minus that root with $N$ is 1 for the 180 completion, 977746361
for the 3380 completion, and 61261289 for the two tangent rows alone.
The checker verifies the sign divisibilities as polynomial identities.
The resultant of $N$ and twice the product of all six $x+i$ has prime
support $2,3,5,13,151$. Hence the residue class of 7801 modulo their
product preserves the unit conditions. The two growing quadratic
factors divide opposite signs for the 3380 completion and for the pair.
This gives $\Theta(X^{1/4})$ inputs with both minimal completions and
a proper split, but also a two-row shortcut. No infinite semiprime
claim follows.

[Exact checker](check_fifth_completions.py) · [Output](completion-checks.txt).
The checker enumerates the polynomial list and tests its integrality.
It finds no candidates for $\{1,2,3,4\}$ and only 150 for
$\{75,80,96,120\}$, recovering the [five-cycle](five-cycle.md).
The displayed progression verifies integrality for the two new
candidates. The open case for a power saving is concentration at a
single fifth offset on inputs outside the fixed-curve description.
