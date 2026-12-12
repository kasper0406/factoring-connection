# How much of a dense family can fixed gcd tests remove?

**Proposed theorem, 12 December 2026.** On a fixed algebraic curve, a useful minimal dependency occurring at the quarter-power scale already admits an affine gcd shortcut. This holds for singular curves and does not require the rows to form a connected cycle. A [positive-offset example](hidden-square.md) shows a genuine obstruction at the eighth-power scale.

## Model and bounds

Use the [page 4 setup](../../relation-bounds.tex). Fix distinct integer offsets $a_1,\ldots,a_m$, $m\ge5$, a constant $C_0$ and positive integers $x,N$ with $|x-\sqrt N|\le C_0$, $X\le N<2X$. Write
$$
U=x^2-N,\qquad R_i=U+2a_i x+a_i^2,\qquad A=\prod_i(x+a_i).
$$
Require all rows nonzero, $\prod_i R_i=Y^2$ minimal among these rows, $\gcd(2A,N)=1$ and $1<\gcd(A-Y,N)<N$. Either sign of $Y$ works since the two gcds are complementary on units. Call this a useful pair. A test $H\in\mathbb Z[x,U]$ succeeds if $1<\gcd(N,H(x,U))<N$. Constants are allowed. Given $N$ there are only boundedly many $x$ to try.

**Unconditional on any fixed finite union of algebraic curves in $(x,U)$.** There are finite lists, independent of $X$, with the following bounds on useful pairs missed by every test in a list.

| Maximum total degree of tests | Missed pairs in $[X,2X)$ |
|---|---|
| 1 | $O(X^{1/6})$ |
| 2 | $O(X^{1/8})$ |

Since $U\equiv x^2\pmod N$, the first list only needs polynomials of degree at most two in $x$ alone. The second list needs at most degree three in $x$ because the construction never uses $U^2$.

Moreover, outside $O(\log X)$ pairs, a finite menu of fixed polynomial parametrisations suffices to obtain a proper divisor. This last assertion allows recovering an integer parameter first. The same menu need not work as polynomials in $x,U$ alone.

**Conditional for all inputs with the fixed offset pattern.** The same statements hold without supplying any curves if one assumes the exceptional-set conclusion of [page 4](../../relation-bounds.tex), which invokes the [December Vojta preprint](https://github.com/openai/math/tree/main/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026). Only confinement to finitely many curves and points is used here. On those curves these bounds also replace the $O_\epsilon(X^{1/4+\epsilon})$ counting step by $O(X^{1/4})$ for minimal pairs even before filtering for usefulness.

All constants and tests may depend on the curves, offsets and $C_0$. This is an existence result. In particular it gives no efficient way to find the exceptional set or to control a growing collection of offset patterns. It provides no general factoring lower bound.

## 1. Lift before parametrising

On each base curve adjoin the square root as an additional coordinate $Y$. This is a finite cover since the equation is monic in $Y$. Work component by component. Components not defined over $\mathbb Q$ have rational points only at intersections with distinct conjugates. Discard these finitely many points and singular points. The [line argument on page 5](../../relation-bounds.tex) excludes infinitely many minimal pairs on an affine line, so take the base image to be nonlinear.

By [Siegel's integral point theorem](https://doi.org/10.1007/s00209-022-03030-7) an absolutely irreducible lifted curve with infinitely many integral points has genus zero and at most two geometric places at infinity. Here one counts the preimages of infinity on the smooth projective model. The normalisation has a rational point from a smooth integral point, so is $\mathbb P^1$ over $\mathbb Q$. Crucially this is applied to the lift, where $Y$ too is a function of the parameter. Parametrising the base alone would miss [square substitutions](README.md).

For completeness, write the morphism to the projective closure as
$$
[p:q]\mapsto [F_x:F_U:F_Y:F_0]
$$
with fixed integral homogeneous forms of equal degree and no common projective zero. At coprime integers $p,q$, integrality implies that the nonzero $F_0(p,q)$ divides the other three values. Its absolute value is bounded by a fixed constant. Indeed the ideal of the four forms contains fixed nonzero integer multiples of powers of both $p$ and $q$ by Bézout in the two affine charts. Also $\max(|p|,|q|)$ is polynomially bounded in $X$. On the unit circle the maximum of the absolute form values has a positive minimum, while the evaluated forms are polynomially bounded since $|Y|\ll X^{m/4}$.

If there are two places at infinity, $F_0$ has two distinct geometric roots. Two rational linear factors have bounded nonzero values after fixed scaling, yielding finitely many pairs. Otherwise $F_0$ is a constant times a power of an irreducible binary quadratic. This quadratic takes one of finitely many nonzero integer values. A definite form gives finitely many solutions. For an indefinite form $ap^2+bpq+cq^2=k$ use
$$
(2ap+bq)^2-(b^2-4ac)q^2=4ak
$$
and the [fixed-norm argument](README.md#stronger-density-statement) to get $O(\log X)$ pairs. The discriminant is nonsquare.

If there is just one place at infinity, it is rational. Move it to $q=0$ so $F_0$ is a constant times a power of $q$. The denominator $q$ is bounded. Fix it in turn, giving finitely many rational polynomial triples $x(t),U(t),Y(t)$ at **integer** $t=p$. This derivation needs no effective version of Siegel.

## 2. Degree and the two signs

Keep only parametrisations giving unboundedly many pairs in the box as $X$ varies. Write $d=\deg x$. Since $U=O(x)$ along them, $\deg U\le d$. Nonlinearity forces $d\ge2$ and
$$
V=U-\lambda x,\qquad 1\le r=\deg V<d
$$
for a suitable rational $\lambda$ cancelling the leading term. Hence $N(t)=x(t)^2-U(t)$ has degree $2d$ and the number of parameters in a dyadic range is $O(X^{1/(2d)})$.

The [polynomial sign identity](polynomial-splits.md) gives $N\mid(A-Y)(A+Y)$ over $\mathbb Q[t]$. If $N(t)$ is irreducible, one sign is divisible by $N$ over that ring. Clear denominators in the quotient by a fixed integer $D>0$. At an integral specialisation $N$ divides $D(A\pm Y)$. For a useful pair the factor $N/\gcd(N,A\pm Y)>1$ divides $D$. Hence the constant test $D$ succeeds for $N>D$. This also handles content and denominator primes without assuming a primitive input polynomial.

Otherwise take a nonconstant irreducible factor $F\in\mathbb Z[t]$ of degree at most $d$. For large $|t|$, $F(t)$ already yields a proper gcd with $N$. More generally any nonzero rational polynomial $h(t)$ divisible by $F$ of degree less than $2d$ has this property after clearing denominators. Indeed $F(t)$ divides both $D'N(t)$ and $D'h(t)$ for a fixed multiplier $D'$ chosen after making $h$ integral. The gcd is at least $|F(t)|/D'$ and at most $|h(t)|=o(N(t))$.

This proves the assertion about the finite menu. For each fixed parametrisation one may recover candidate integers $t$ by solving $x(t)=x$ on the two monotone tails by binary search and checking the finite middle. Use $U(t)=U$ to check membership. Once the menu is known this takes polynomial time in $\log N$ with family-dependent constants. It does not require the supplied factors or the square root $Y$. A fixed row list can itself be checked quickly. The point is to identify where the factors are encoded.

## 3. Remove the parameter for the two largest exponents

For $d=2$, $r=1$, the polynomials $1,x,V$ have distinct degrees and span a three-dimensional space. Reduction modulo $F$ has target dimension at most two. A nonzero kernel vector gives an affine expression in $x,U$, divisible by $F$ on the parametrisation and of parameter degree at most two. Clear its scalar denominator and apply the preceding gcd argument.

For $d=3$, $r=1$ or $2$. Use $1,x,V,xV$, of distinct degrees $0,3,r,3+r$. The target dimension is at most three and $3+r<6$, so the same argument gives a test of total degree at most two. This needs only rational linear algebra. The remaining degrees $d\ge3$ after the affine tests and $d\ge4$ after the quadratic tests give the two bounds in the table.

In the quartic-input case the shortcut has an additional interpretation. A rational linear factor with root $t_0$ gives the test $x-x(t_0)$ after scaling. Otherwise a reducible quartic splits as two quadratics whose leading coefficients can be normalised to match $x(t)$. Their mean is $x(t)+c$ for a constant $c$, since the cubic coefficients of $N$ and $x^2$ agree. Thus $(x+c)^2-N$ is the square of their half-difference. This recovers the [two types of cycle shortcut](cycle-shortcuts.md) for useful quartics without assumptions on a cycle graph.

## Is degree three in the bucket necessary?

For $d=3$ a factor of degree one or two can already be handled by the affine span $1,x,V$. The unresolved case is two irreducible cubic factors. For either such factor $F$ no nonzero affine test vanishes identically modulo $F$. Indeed, modulo $F$ we have $U=x^2$. An affine relation would make $x$ satisfy a rational polynomial of degree at most two in the cubic field $\mathbb Q[t]/(F)$. Thus $x$ would reduce to a rational constant $b$ by the tower law. Then $V$ would reduce to $b^2-\lambda b$, impossible since $0<\deg V<3$. Every fixed nonzero affine test therefore has nonzero resultant with $N(t)$ and can only detect primes in a fixed finite set. This leaves the existence question for actual useful rows, including whether fixed small factors intervene.

One elementary exclusion applies when $r=1$. Translate $x$ to $z=x-\lambda/2$, the offsets to $b_i=a_i+\lambda/2$, and use $v=z^2-N=V+\lambda^2/4$ as the linear parameter. Suppose the $b_i$ are all strictly of the same sign and every row $v+2b_i z(v)+b_i^2$ is squarefree as a cubic polynomial. A square identity would require each of the three roots of each row to be shared. At a shared root of rows $i,j$ we have $v=b_i b_j$, and at most two rows can meet since the equation in $b_i$ is quadratic. Thus each offset has three distinct neighbours. By Viète the sum of the three products $b_i b_j$ is constant over vertices, since the two highest coefficients come solely from $2b_i z(v)$. At the vertex of least absolute value this sum is strictly below $3\min |b_i|\max |b_i|$, and at the greatest it is strictly above. This excludes the stated case. Mixed signs, tangencies and $r=2$ require other arguments.

## Checks and boundaries

[Linear-algebra checks](check_finite_tests.py) · [Output](finite-test-checks.txt) · [Matching obstruction](hidden-square.md)

The cubic fixtures test the algebraic compression step only. They are not claimed to come from minimal row families. The open question for affine tests is whether a cubic parametrisation with irreducible cubic sign factors can support these row identities. The [earlier fixed-vector work](../../../polylog_factoring_2026_11_27/large-conic-batch.md) also uses gcds of polynomial values, in a different model where the vector is given and a representation is hidden.
