# Five rows that separate affine and quadratic square roots

**12 December 2026. Proposed unconditional result in the fixed-menu model.**
The [linear-remainder cubics](cubic-five.md) surrender their parameter to
one affine square root. A quadratic remainder changes the answer. We
construct infinitely many inequivalent five-row patterns on cubic base
curves for which the $O(X^{1/12})$ bound in
[parameter recovery](parameter-recovery.md) is sharp.

A menu consists of finitely many fixed rational expressions in
$x=\lfloor\sqrt N\rfloor,U=x^2-N$ with rational coefficients. Each may
also use either sign of one **exact rational** square root of an affine
expression in $x,U$. Failed roots and poles reject that candidate.
Test gcds with both the reduced numerator and denominator. Finite
branching among these tests is allowed.

For each family and each menu there are $\Theta(X^{1/12})$ distinct
inputs in $[X,2X)$ on which the entire menu fails. On these inputs
the five rows give a minimal square dependency and proper unit split.
One square root of a **quadratic** expression in $x,U$ and rational
arithmetic suffice to recover the factors. In any fixed finite rational
window containing the offsets, only $O(\log X)$ parameters in the range
can have extra dependencies.

The rows are signed. The shared-root graph has **two components** of
sizes three and two. Each component has negative product at the input.
Their union is minimal for rational squares, though it is reducible if
one discards all constant square classes. The distinction matters for
any proposed non-degeneracy condition. There is no restriction here
on a general factoring algorithm. For example, the square root of the
known full row product already lies outside the affine model.

## 1. An explicit example

In normalised coordinates write
$$
q=(2448t^2+948t+737)/3185,\quad X_0=tq/2,\quad V=q-1,\quad
M=X_0^2-V,\qquad R_j=V+2jX_0+j^2=(1+jt)q+j^2-1 .
$$
Use the five rational labels
$$
-1,\ 1,\ k=-948/3185,\ \ell=12/13,\ m=-4/5.
$$
Write $a=2448/3185$, $h=3992/1343$, $b=-8/17$. The rows are
$$
\begin{aligned}
R_{\pm1}&=(1\pm t)q,\\
R_k&=ak(t^2-1)(t-h),\\
R_\ell&=a\ell(t-b)(t+1/2)^2,\\
R_m&=am(t-b)(t-2/3)^2 .
\end{aligned}
$$
The two roots of $q$ have the same image $(0,-1)$, giving the
two branches required by the [node criterion](parameter-recovery.md#4-a-test-at-degree-six).
A row through the node has an extra linear factor. The row at $k$
joins those two factors and leaves the single unmatched root $h$.
The remaining two rows are tangent and share a third point.

Take $t=h-w^2/87295$ and $D=249263459866898750$. In the actual bucket use
$$
C=-D X_0,\quad x=C-1,\quad U=D^2V-2C+1,\quad
N=C^2-D^2V,\quad i_j=1-Dj.
$$
Thus $x+i_j=C-Dj$ and $(x+i_j)^2-N=D^2R_j$. All offsets are integers
and $C,D^2V$ have integer coefficients in $w$. The coefficient of $w^2$
in $t$ makes $-ak\ell m(t-h)$ a rational square, so the five-row product
is a square. For large positive $w$, $0<D^2V<2C-1$ by degrees, hence
$x=\lfloor\sqrt N\rfloor$.

At **$w=200000005887$** this gives a 465-bit semiprime. The
[checker](check_nodal_cubic.py) evaluates every subset, verifies both
sign gcds, certifies both primes by recursive order tests and recovers
the factors independently from the quadratic radicand. The
[output](nodal-cubic-checks.txt) gives the integers. This is a constructed
example. The count below does not assume infinitely many semiprimes.

## 2. Why affine square roots fail

Write $t=h+d w^2$, where $d=-1/87295$ in the example. The affine
span of $1,x,U$ is precisely the span of $1,q,tq$. Every member $H$
therefore takes the same value at the roots $t_1,t_2$ of $q$. But
$$
(t_1-h)(t_2-h)=q(h)/a=9245521/898704
$$
is a nonsquare already modulo 29. Also $M$ is an irreducible sextic
by reduction modulo 29. Both checks are independent of the large lift
and scale.

If a nonzero $H$ is a square in $\mathbb Q(w)$, write its square root
as $f(t)+wg(t)$ and compare the odd part. Either it was already a
square in $\mathbb Q(t)$ or
$H=(t-h)(ut+v)^2/d$ with rational $u,v$, by unique factorisation and
degree at most three. In the latter case the common value at $t_1,t_2$
cannot be zero since a nonzero linear polynomial cannot vanish at both.
Multiplying the two evaluations makes $q(h)/a$ a rational square,
a contradiction. This proves the function field obstruction.

**Passing to numerical tests.** A fixed nonzero even polynomial in $w$
that is nonsquare over $\mathbb Q(w)$ takes square values only
$O(1+\log W)$ times for $1\le w\le W$. Remove square factors, retaining
the constant square class. A nonsquare constant contributes only zeros
of removed factors. The remaining nonconstant squarefree polynomial
has even degree, since the nonzero roots occur in opposite pairs and
zero has even multiplicity. Clear denominators by a square. Degree two
gives the [fixed-norm bound](README.md#stronger-density-statement).
In higher degrees the squarefree model has positive genus and
[Siegel's theorem](https://doi.org/10.1007/s00209-022-03030-7) gives
finitely many integral points. An integer that is a rational square
has an integral square root.

Consequently, apart from $O(1+\log W)$ exceptions, every successful
affine root in a fixed menu can be replaced by one of two rational
functions of $t$. It remains to rule out proper gcds of such functions.

Put $s=w^2$. The polynomial $P(s)=D^2 M(h+ds)$ is irreducible and
integral. There is no fixed prime divisor of $P(w^2)$ in the example.
The leading coefficient is $144^2$, and the certified sample avoids
every prime up to 12. For larger primes use the degree-12 root bound.
In particular $P$ is primitive. Reduce each rational test in $s$ to
coprime integer polynomials, clearing constant denominators. An entry
divisible by $P$ takes values divisible by $N$ by Gauss's lemma.
Otherwise its gcd with $N$ divides a fixed nonzero resultant. Avoid
all primes of the finitely many nonzero resultants by CRT, using the
absence of fixed prime divisors. Only one entry can contain $P$, so
numerical cancellation cannot destroy its full divisibility. Zero
entries are harmless. Include $2$ and every desired $x+i$ for a fixed
integer window among the coprime tests, since each $x+i$ has degree
three in $s$.

This gives an arithmetic progression of positive density with the unit
condition and no successful menu entry. The exceptional parameters from
the square tests cost $O(\log X)$. Since $N$ eventually increases and
has degree 12 in $w$, the asserted count follows once the sign split
and minimality are checked.

## 3. What one quadratic square root buys

From the bucket form the two affine expressions
$$
Q=1+(U+2x+1)/D^2=q(t),\qquad B=-2(x+1)/D=tq(t).
$$
Then
$$
w=\pm\frac{\sqrt{Q(B-hQ)/d}}{Q}.
$$
The radicand has total degree at most two. The signs just exchange the
two sextic factors. The checker verifies their exact polynomial gcds
with the two signs of the dependency.

Here is the general sign argument. In the $w$ coordinate write
$A=\prod(x+i_j)$ and choose the polynomial square root $Y$ of the row
product. It is odd in $w$ since the unlifted product has exactly one odd
root $h$. At each root of $P(s)$, $A$ is nonzero by irreducibility and
the degree of each entry. The two opposite values of $w$ above it are
nonzero and $Y^2=A^2$ there. Exactly one lies on each sign. Hence the
polynomial gcds of $P(w^2)$ with $A\pm Y$ each have degree six. Clearing
fixed denominators, both divide fixed multiples of the corresponding
integer values. A growing degree-six divisor of both multiples forces
a growing numerical gcd by Bézout. On units the two gcds are coprime
and complementary, hence proper for large parameters.

## 4. No other fixed row dependency

Work with rational labels in normalised coordinates. This is equivalent
to rational offsets after translation and scaling. It suffices to classify
square identities in $\mathbb Q(w)$ by the even-polynomial bound above.
All roots except $h$ of a selected product in $t$ must occur with even
multiplicity. At most two labels can vanish at any root.

The following small-prime facts are checked by exact finite arithmetic
in the script. They hold for the whole progression in section 5.

* Modulo 131 both $q$ and $q-1$ are irreducible quadratics. Thus the
  row at 0 cannot occur. Its roots are irrational and it cannot share
  either with a second rational label, since $q=1$ there and $X_0=t/2$.
  The two rows at $\pm1$ occur together or neither occurs. Their remaining
  simple roots force $k$ and conversely. Likewise $\ell,m$ force each
  other at $b$.
* Outside these rows every cubic is squarefree. Indeed
  $\operatorname{disc}_t R_j$ divided by $(j-\ell)(j-m)$ is a quartic
  whose reduction has degree four and no roots modulo 131. Its leading
  coefficient is a unit, so rational roots with a denominator divisible
  by 131 are impossible too.
* Other rows cannot use the five displayed rows as mates away from $h$.
  At paired roots both slots are occupied, and a double root cannot
  cancel a simple incidence. All roots of any outside row must therefore
  be rational. A shared point has $q=1+ij$ and $tq=-(i+j)$, determining
  $t$ unless $q=0$, which belongs only to $\pm1$.
* Every such label is integral at 131. For a label of negative valuation,
  the discriminant divided by $j^6$ reduces to the nonsquare $-27a^2$,
  contradicting splitting. A label reducing to zero gives the irreducible
  quadratic $q-1$ on reduction. A primitive polynomial split over the
  rationals reduces to a product of linear factors and constants, so
  this too is impossible.

For each nonzero residue $j$ keep it initially if $R_j$ splits completely
modulo 131, allowing multiplicities. At every distinct root $y$ other
than the reduction of $h$, demand the partner $-yq(y)-j$ in the current
list. Delete failing labels simultaneously and repeat. The sizes are
**20, 4, 0**. Collisions can only weaken these requirements. No genuine
outside support can disappear, since its characteristic-zero roots
are integral at 131 and all required partners would still be present.
Thus the only possible components are the initial three and two.
Their individual products have negative sign because $\ell m<0$ and
the full product is square. Only the union works. This proves minimality
and uniqueness outside the logarithmic exceptional set for each fixed
finite window, with no bound uniform in that window.

## 5. Derivation and infinitely many patterns

Translate and scale two labels through a common point to $-1,1$.
Use $t=2X_0/(V+1)$ and write $q=V+1$. The inverse is rational. The
quadratic $q=a(t^2-1)-kt+1$ makes the third cubic meet the two node
rows at $t=\pm1$. The remaining pair of cubics should meet at
$b=-(\ell+m)/(1+\ell m)$ and have double roots elsewhere.
One solution is
$$
\begin{aligned}
\ell&=24z/(9z^2+16), &m&=-8z/(z^2+16),\\
a&=16\ell^2m^2(1+\ell m)/(\ell-m)^2,
&k&=-a(\ell+m)(3\ell m+1)/(2\ell m(1+\ell m)),\\
h&=(k^2-a)/(ak).
\end{aligned}
$$
Indeed $16\ell^2m^2+9(\ell+m)^2+12\ell m=0$.
Direct substitution gives the factorisations in section 1 with the two
double roots replaced by $-z/4$ and $4/(3z)$. The example is $z=2$.

Take positive integers $z\equiv2\bmod(29\cdot131)$ and omit the finitely
many degeneracies of these rational functions (poles, coincidences,
zero leading coefficients and collisions of the indicated distinct
roots). All data used in the two reductions are integral at those primes
with unit denominators, and retain their residues. In particular $q(h)/a$
remains nonsquare and $M$ irreducible. Here $a>0$, $\ell m<0$ for large
$z$. The ratio of distances from $\ell$ and $-1$ to 1 varies with $z$,
so there are infinitely many patterns even up to affine label changes.

For completeness one can impose integrality without needing any conjecture
on primes in polynomial sequences. First set $d_0=-ak\ell m$. The square
class of the full product is $d_0(t-h)$. Use $t=h+d_0 y^2$ and let
$F(y)=X_0(t)$, $J(y)=V(t)$ of degrees six and four. Take a finite set
of primes containing all primes up to 12, all coefficient and label
denominator primes and all primes of the numerator of the leading
coefficient of $F$. Put $y=w/L$ with $L$ a large common power of the
product of these primes. For each such prime $p$ choose the exponent
of $p$ in $D$ to be
$$
6v_p(L)-v_p(\operatorname{lc} F).
$$
Take no other prime factors and choose the sign so $C=-D F(w/L)$
has positive leading coefficient. For large powers the labels $Dj$
are integral, every lower coefficient of $C$ is integral and divisible
by $p$, and every coefficient of $D^2J(w/L)$ is divisible by $p$.
The leading coefficient of $C$ is a unit at each such prime. These
assertions follow by comparing the exponents with the degree of each
term. Outside the set all coefficients are integral and the leading
term is a unit. Thus $w=1$ avoids each selected prime in $N$ and the
degree bound handles all others. The bucket and proof above apply with
$d=d_0/L^2$ and the new signed $D$.

This proves sharpness in the stated operation model independently of
the Vojta preprint. The examples do not establish hardness for growing
menus, modular roots, rounding or adaptive discovery.
