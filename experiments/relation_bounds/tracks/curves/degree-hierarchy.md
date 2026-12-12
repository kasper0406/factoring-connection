# A strict hierarchy for polynomial gcd tests

**12 December 2026. Unconditional, restricted model.** Let $x=\lfloor\sqrt N\rfloor$. A degree-$k$ menu is a fixed finite set of integer polynomials $h$ of degree at most $k$. It succeeds if some $\gcd(N,h(x))$ is strictly between 1 and $N$. The coefficients and number of tests are independent of input size. A test in $x,U=x^2-N$ reduces to this model by replacing $U$ by $x^2$ before measuring degree. This can change the degree.

Every step from $k-1$ to $k$ is strict for $k\ge2$ even with a minimal dependency on the **same two offsets 1 and 2**. The success criterion is coverage on all sufficiently large family members, and any fixed lower-degree menu misses a positive proportion within the family. For the original question with five or more rows, the [five- and six-cycle cases](#back-to-longer-dependencies) separate the first levels. The two-row theorem does not establish a long dependency at every level.

## The exact algebraic test on a supplied family

Write $x=x(t)$ and $N=M(t)$ with integral polynomials and $M$ nonconstant. Say a test gives a *polynomial split* if
$$
0<\deg\gcd_{\mathbb Q[t]}(M,h(x(t)))<\deg M.
$$
This suffices for a proper numerical gcd at every sufficiently large positive parameter. In fact, for the primitive integral polynomial gcd $D$ with positive leading coefficient, the numerical gcd is between $|D(t)|$ and $C|D(t)|$ for fixed $C$. Divide both polynomials by $D$ using Gauss's lemma. The remaining polynomials are coprime over $\mathbb Q$, so Bézout bounds their common integer divisor by a fixed nonzero integer. The same comparison works for rational polynomials at integral specialisations with fixed denominator factors absorbed into the bounds.

Here is a recipe for the least splitting degree. For each distinct irreducible factor $F$ of $M$, compute the minimal polynomial $p_F(Z)$ of $x(t)$ in the field $\mathbb Q[t]/(F)$. Equivalently, take the primitive irreducible part of $\operatorname{Res}_t(F,Z-x(t))$. Each $F$ divides $h(x(t))$ exactly when $p_F\mid h$. This yields the following criterion.

* With at least two distinct $p_F$, the minimum is $\min_F\deg p_F$.
* If they all coincide with $p$, try $p$ itself. If $M\nmid p(x(t))$, degree $\deg p$ works because some multiplicity is missing. If $M\mid p(x(t))$, no polynomial split exists at any degree.

For the numerical converse, suppose no prime divides all $M(t)$ on the admissible progression, and $M$ is primitive. Each unsuccessful test either gives the entire input by Gauss's lemma or detects only primes from a fixed finite set by Bézout. Choose residues avoiding those primes simultaneously by CRT (parametrise the progression first). This leaves a positive-density subprogression on which the entire menu fails. For applications with extra restrictions, those restrictions must still hold there. Below we ensure this explicitly. Fixed prime divisors can defeat an algebraic lower bound by a constant gcd test.

## Two positive offsets realise every degree $d\ge2$

Put $k=\lfloor d/2\rfloor$ and let $t$ run through sufficiently large positive multiples of 6. Define
$$
y=2t+1,\qquad z=\begin{cases}6t& k=1,\\2t^k&k\ge2,\end{cases}
\qquad D=3y^{d\bmod 2},
$$
$$
x=\frac{D(z^2-y^2)-3}{2},\qquad N=(x+1)^2-Dy^2.
$$
These are integral polynomials. Here $Dy^2<2x+1$ eventually since $D(z^2-2y^2)>2$, so $x$ is the floor square root. The input is odd as seen from the two factors below. The residuals at 1 and 2 are $Dy^2,Dz^2$. Both have 3-adic valuation odd, and their product is a square. Thus this dependence is minimal. With $A=(x+1)(x+2)$ and $B=Dyz$, one gets
$$
F_\pm=\frac{D(z\pm y)^2-1}{2},\qquad N=F_-F_+,\qquad A\pm B=N+F_\pm.
$$
Both factors are odd because $z\pm y$ is odd and $D\equiv3\bmod4$ on this progression. Both factors exceed 1 for large $t$. The unit condition $\gcd(2A,N)=1$ holds on a positive proportion as proved below.

### Why lower degrees fail

Each $F_\pm$ has degree $d$ and constant term 1. Its reciprocal polynomial is Eisenstein at 3. Every positive-degree coefficient of $F_\pm$ is divisible by 3, and the leading coefficient is divisible just once since the leading coefficient of $z\pm y$ is prime to 3. In particular both factors are irreducible and distinct.

We show that $x$ takes $2d$ different values at the $2d$ roots of $N$. At a root of $F_\sigma$ ($\sigma=\pm1$), put $r=z+\sigma y$. Then
$$
Dr^2=1,\qquad x+1=-\sigma y/r,\qquad (x+1)^2=Dy^2.
$$
If another root with sign $\sigma'$ has the same $x$, its $y'$ equals $\zeta y$ with $\zeta^2=1$ for even $d$ or $\zeta^3=1$ for odd $d$. It follows that $r'=(\sigma'/\sigma)\zeta r$ and $z'=(\sigma'/\sigma)\zeta z$. Since $z$ is a nonzero constant times $(y-1)^k$,
$$
(\zeta y-1)^k=(\sigma'/\sigma)\zeta(y-1)^k .
$$
Unless $\zeta=1$ and $\sigma'=\sigma$, this is a nonzero polynomial equation of degree at most $k$ over $\mathbb Q(\zeta)$ (compare roots if $\zeta\ne1$). But $y$ has degree $d$ over $\mathbb Q$, and $k[\mathbb Q(\zeta):\mathbb Q]<d$ in both parity cases. This is impossible. The remaining case gives the same parameter.

Consequently $p_{F_-}$ and $p_{F_+}$ are distinct of degree $d$. One degree-$d$ test works, and every nonzero lower-degree test is coprime to $N(t)$ as a polynomial. This includes $x+1,x+2$. Since $N(0)=1$, restricting $t$ to multiples of 6 and all primes in the finitely many relevant resultants avoids every such prime. The unit condition and simultaneous failure follow on this progression. The map $N(t)$ is eventually increasing of degree $2d$, giving $\Theta(X^{1/(2d)})$ missed inputs in $[X,2X)$, with constants depending on the menu and $d$.

For example, at $d=3$ a working test is $8x^3+12x^2-75x-80$. At $t=12$ one has $x=170961$, $N=29227958569=82837\cdot352837$. This is an example of a cubic test. The lower bound concerns a family, since any single example can be split by hard-coding a factor.

## Back to longer dependencies

* The [five-cycle](five-cycle.md) admits the linear test $x+60$. In the [six-cycle](shifted-cycles.md), the two quadratic factors are irreducible, with distinct degree-two projected polynomials. This gives a degree-two test and excludes finite linear menus. For the density argument in either case take the known unit semiprime parameter modulo every small prime and every resultant prime it avoids. At the two semiprime factors themselves the nonzero quartic cannot vanish on every residue, since its leading coefficient is prime to them and they exceed four. CRT gives a progression of units avoiding all required primes. Only $O(\log W)$ parameters up to $W$ can fail minimality.
* The [eleven-offset window](hidden-square.md) has a minimal five-row dependency that escapes every fixed finite polynomial menu on a positive proportion. Its two quartic factors project to the same polynomial. The [parameter recovery proof](parameter-recovery.md) explains the role of one additional square root.

The hierarchy is about the degree of the **argument to a gcd**. For the two-row family a single square root of the product of the two residuals works at every level. Degree does not imply a bit-time hierarchy. Compare [the repository's distinction between computing all values and detecting one nonunit](../../../../notes/direct_split_poly.md).

[Exact classifier and tests](check_degree_hierarchy.py) · [Recorded output](degree-hierarchy-checks.txt)
