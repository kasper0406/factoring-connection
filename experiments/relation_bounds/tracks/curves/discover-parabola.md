# Finding a hidden parabola from one integer

**Proposed unconditional algorithm, 12 December 2026.** The [parameter recovery proof](parameter-recovery.md) assumed a supplied family. Here the input integer alone suffices under a structural promise. The cost is polynomial in the bit length even when both the pattern and the curve change with the input.

## Statement

Set $x=\lfloor\sqrt N\rfloor$, $U=x^2-N$. Suppose some $m\ge5$ distinct integer offsets $|i|\le H$, $H\ge2$, give nonzero signed rows $R_i=U+2ix+i^2$, with $\prod R_i=Y^2$, $\gcd(2A,N)=1$ and $1<\gcd(A-Y,N)<N$ where $A=\prod(x+i)$. Minimality is unnecessary.

Assume there is a rational parabola through $(x,U)$ of the form
$$
T=U-\lambda x,\qquad x=aT^2+bT+c,\qquad a\ne0.
$$
After substituting its coordinates in the product of the selected rows, the polynomial in $T$ must be a nonzero constant times a polynomial square, possibly times **one linear factor**. A square at just one point does not imply this promise. It holds for the [five-cycle](five-cycle.md), [six-cycle](shifted-cycles.md) and [hidden square](hidden-square.md). It is also necessary for the polynomial lifts of such parabolas in the [one-place argument](parameter-recovery.md#1-the-ambiguity-has-order-at-most-two), since the base parameter then has degree one or two in the normalisation parameter and at most one finite branch value.

There is an absolute $C$ such that if $N>H^C$, the algorithm finds a proper divisor using only $N$. In particular this works asymptotically for $H=N^{o(1)}$. Neither $H$, $m$, the offsets, the parabola nor a menu of families is supplied. The proof does not optimise $C$. It establishes a polynomial bit bound with exact lattice reduction and polynomial factorisation over $\mathbb Q$. The [reference implementation](discover_parabola.py) uses SymPy for the small univariate polynomials.

## 1. Why the unknown equation is small

Call a rational number small if its absolute numerator and positive denominator are bounded by $H^{O(1)}$ with **absolute** exponents. A bounded number of arithmetic operations, or taking a rational root of a nonzero bounded-degree polynomial with small coefficients, preserves smallness. We prove that $\lambda,a,b,c$ are small from at most five offset labels.

The restricted row is $T+(\lambda+2i)x(T)+i^2$. At most one is linear. At most three quadratics have double roots since their discriminant
$$
(1+(\lambda+2i)b)^2-4a(\lambda+2i)((\lambda+2i)c+i^2)
$$
is cubic in $i$. Two different rows can share only the point
$$
(x,U)=(-(i+j)/2,ij).
$$
A point is on at most two rows since the offset satisfies a monic quadratic. Pair the simple roots at each common point, ignoring double roots which contribute even multiplicity. There is at most one unpaired simple incidence. Each pair is an edge between distinct offsets, and these edges form a simple graph of maximum degree two.

### All rows quadratic

The total degree is even, so every simple incidence is paired. The simple-root rows form cycles. There are at least two such rows, hence at least three since a two-cycle is impossible. Three distinct edge points are noncollinear because they lie on a nonsingular conic.

For an indeterminate $l$ interpolate the values of $(U-lx)^2$ at three such points by a unique affine polynomial $L_l(x,U)$. Its coefficients are polynomials of degree at most two in $l$ with small coefficients. Our conic must be $(U-\lambda x)^2=L_\lambda(x,U)$.

* With a fourth edge point, imposing its equation gives a nonzero polynomial in $l$. Otherwise affine interpolation would reproduce all of $U^2,xU,x^2$ at the fourth point, hence every conic. The product of two lines through pairs of the first three points contradicts this.
* With only three edges there is a tangent row. Impose zero discriminant on restricting $(U-lx)^2-L_l$ to that line. This condition is not identically zero. Choose a finite slope $l$ of a chord of the three points not parallel to the tangent line. There are at least two distinct finite chord slopes. At this $l$ the interpolated conic is the union of the chord and its distinct parallel through the remaining point. It meets the test line in two distinct finite points.

Thus $\lambda$ is small, and comparison of coefficients gives small $a,b,c$. Four edges can be chosen on at most five vertices by taking consecutive edges of one cycle, or a triangle and one other edge.

### A linear row

Here $\lambda=-2i_0$ is known from the linear offset. Translate to
$$
t=U+2i_0x+i_0^2,\quad X=x+i_0=\alpha t^2+\beta t+\gamma,\quad v=i-i_0.
$$
The rows become $t+2vX+v^2$. The row $v=0$ has one simple root. Total degree is odd, so there is exactly one unpaired simple incidence, even if a tangent also vanishes there. With $r\le3$ double-root rows the edge count is $m-1-r\ge1$. There is one path starting at zero (possibly the isolated vertex) and any other nontrivial components are cycles.

* Three edge points determine $X(t)$ by interpolation. Their $t$ coordinates are distinct because $X$ is a function of $t$. Choose three consecutive edges on a path or cycle and include the anchor, costing at most five offsets.
* With exactly two edges, vary a quadratic through the two points by adding $z(t-t_1)(t-t_2)$. There is a tangent row $v\ne0$. Its discriminant as a polynomial in $z$ has leading coefficient $4v^2(t_1-t_2)^2\ne0$. This gives small coefficients. The two edges form a path from the anchor.
* With one edge there must be three double-root rows. Their offsets determine the entire cubic
  $$1+4\beta v+(4\beta^2-16\alpha\gamma)v^2-8\alpha v^3$$
  by its three distinct roots and constant term. This determines $\alpha,\beta,\gamma$.

Undoing the translation proves the claim uniformly, even as $m$ grows.

## 2. Recover the curve by one lattice reduction

Form the rank-five lattice of integer relations on $(1,x,U,x^2,xU,U^2)$. A basis subtracts each of the last five entries times the first coordinate vector from its own coordinate vector. The primitive implicit conic is a lattice vector of small norm by section 1. The first vector from [LLL reduction with parameter 3/4](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf) has norm at most four times the shortest and is therefore also small.

Any independent quadratic relation would restrict to a **nonzero** polynomial in $T$ of degree at most four with small coefficients. Indeed in coordinates $(x,T)$ the ideal of the graph is generated by $x-aT^2-bT-c$. A rational root of that nonzero restriction would be small, forcing $x,U,N$ small. Choosing $C$ large enough rules this out. Thus LLL recovers the implicit conic up to scalar. Its homogeneous quadratic part determines $\lambda$, and the linear and constant terms then give the graph. The separation argument explains why a smaller input can have a misleading shorter relation.

## 3. First try rational polynomial factors

Write $\lambda=p/q$ in lowest terms, $q>0$, and use the integral coordinate $z=qU-px$. Substitute $T=z/q$ to get the quartic $M(z)=x(z)^2-U(z)$, which takes value $N$. Test by gcd the common denominator of the two coordinate polynomials and the numerator of the leading coefficient of $M$. Both are small.

If $M$ is reducible over $\mathbb Q$, take a primitive integral irreducible factor $F$ of degree $1\le j\le2$. Its coefficients are small by the leading coefficient and root bounds after clearing denominators. At the input, $|z|$ is between $N^{1/4}H^{-O(1)}$ and $N^{1/4}H^{O(1)}$ by dominance of the quadratic term for large $C$. Consequently $|F(z)|$ is between $N^{j/4}H^{-O(1)}$ and $N^{j/4}H^{O(1)}$. It divides a small denominator multiple of $N$. Thus its gcd with $N$ is proper.

If $M$ is irreducible and the row product is a constant times a square, the nonzero square at our input forces the constant to be a rational square. In the polynomial ring $M$ divides one of $A\pm Y$. Outside the primes in the two coefficient tests, all row and root polynomials have integral coefficients locally. For $Y$ this follows by taking the minimum coefficient valuation, which doubles on squaring by Gauss's lemma. Polynomial division by $M$ also preserves local integrality since the leading coefficient is a unit. Therefore if both coefficient tests are coprime to $N$, one sign vanishes modulo **all** of $N$, contradicting usefulness on units. This local argument avoids paying a denominator bound exponential in the number of rows.

## 4. Finding the hidden linear factor

We are left with an irreducible quartic and one unmatched simple root $s$. Odd degree forces the linear row, so $i_0=-\lambda/2$ is now known. Use the translated notation of section 1. The linear row alone gives candidate $s=0$. Otherwise its neighbour is $v_1=-2\gamma$ since the shared root is zero. At a nonzero offset $v$ entered from $u$, one root is $uv$ and the other is
$$
s_v=-\frac{1+2\beta v}{2\alpha v}-uv.
$$
Record $s_v$ as the candidate if the path ends here. Otherwise the next offset must be $s_v/v$. Stop before a noninteger, a repetition or an absolute value exceeding $2N$. This includes the true endpoint regardless of disconnected components.

**The walk is short.** Clear denominators in
$$2\alpha v^2(u+w)+2\beta v+1=0$$
to get $A_0v^2(u+w)+B_0v+D_0=0$ with integral coefficients, using a common denominator also clearing $2\gamma$. Choose a prime $\ell\nmid A_0D_0$ of size $O(1+\log |A_0D_0|)$, possible by the elementary Chebyshev bound on the product of primes. Every internal $v$ is nonzero modulo $\ell$. Each ordered edge satisfies
$$A_0 u^2v^2+B_0uv+D_0(u+v)+E_0=0.$$
There are at most $2\ell$ such pairs modulo $\ell$ by fixing $u$. A repeated ordered pair could be run backwards uniquely until the initial zero matched an internal vertex, which is impossible. Hence there are at most $2\ell$ edges. The prime is only for the proof. Even for a spurious decoded parabola, its coefficients have polynomial bit length and this walk costs polynomial time.

## 5. Splitting without the missing square class

Set $M(t)=X(t)^2-t$ in translated coordinates. For the true endpoint the product is $d(t-s)Q(t)^2$ with some unknown $d\in\mathbb Q^\times$. At a root $\tau$ of $M$ the product equals $A(\tau)^2\ne0$ since no quadratic $X+v$ is divisible by the irreducible quartic. Therefore $d(\tau-s)$ has a square root $\xi$ in $\mathbb Q(\tau)$. Conversely $\tau=s+\xi^2/d$, so $\xi$ has degree four. Its monic minimal polynomial $f$ satisfies
$$
f(Z)f(-Z)=\frac{d^4}{\alpha^2}\,M(s+Z^2/d).
$$
Indeed the two sets of four roots are distinct since each value of $\tau$ under the four embeddings is distinct and $\xi\ne0$. Splitting $f$ into even and odd parts and multiplying by $\alpha/d^2$ gives
$$
M(s+L)=g(L)^2-dL h(L)^2
$$
with $g$ quadratic of leading coefficient $\alpha$ and $h$ at most linear. At the actual input $d(t-s)$ is a rational square. Thus $g(t-s)^2-N$ is a rational square.

We can recover candidates for $g$ **without knowing $d$ or the other components**. Write $M(s+L)=\sum m_j L^j$ and $g=a_0 L^2+zL+b_0$ with $a_0=\sqrt{m_4}$ and either sign $b_0=\pm\sqrt{m_0}$ (negate $g$ if necessary). The discriminant of $(g^2-M(s+L))/L$ must vanish:
$$
(z^2+2a_0b_0-m_2)^2-4(2a_0z-m_3)(2b_0z-m_1)=0 .
$$
This is monic quartic in $z$. Try every rational root, skipping nonsquare constants. For the correct endpoint, $s$ is small by the path formula on actual offsets. The rational root bound makes all coefficients of $g$ small, independently of $d$.

For $G=g(t-s)$ test $R=\sqrt{G^2-N}$ exactly. The numerator and denominator of $G$ have sizes at most $N^{1/2}H^{O(1)}$ and $H^{O(1)}$, respectively, by the same growth estimate as in section 3. The denominator of a rational $R$ divides that of $G$. Both reduced numerators of $G\pm R$ are nonzero and of absolute value below $N$ for large $C$. Their product is a multiple of $N$, so each gives a proper gcd. All root finding and factorisation here has bounded degree and polynomial coefficient bit length. Deterministic polynomial-time algorithms over $\mathbb Q$ suffice.

## Coverage and checks

The proof in section 1 uses at most five offset labels and a bounded number of choices for their roles. Thus only $O(H^5)$ distinct rational parabolas can occur, counting all support sizes at once. All are absolutely irreducible. The [uniform plane-curve estimate of Pila](https://people.maths.ox.ac.uk/pila/alcurves.pdf) in the box of side $O(\sqrt X)$ gives
$$
O\big(H^5 X^{1/4}(\log X)^7\big)
$$
distinct inputs in $[X,2X)$ under this structural promise. In particular for $H=X^{o(1)}$ this is at most $X^{1/4+o(1)}$. The fixed [five-cycle](five-cycle.md) attains the power $1/4$. The decoder avoids enumerating even the polynomial number of possible curves.

Run **python3 check_discovery.py** or pass an integer to **python3 discover_parabola.py N**. The [checker](check_discovery.py) calls the decoder with $N$ alone, then uses known supports to verify every subset and both gcds separately. [Recorded results](discovery-checks.txt) cover two cycles, four different hidden paths and a 120-bit example with recursively certified prime factors. The 56-bit example from the previous note fails the short-relation step. The larger tests are constructed inputs, with no assertion of primality except where explicitly certified.

This is different from [testing a kernel basis on explicit rows](../../../../notes/detqs_results.md#7-conditional-algorithm-cost-and-comparison-with-av). Here the decoder never reads the row list. The argument does not cover accidental square values, two-place parametrisations, higher-degree base curves or arbitrary inputs. It does not depend on the Vojta preprint.
