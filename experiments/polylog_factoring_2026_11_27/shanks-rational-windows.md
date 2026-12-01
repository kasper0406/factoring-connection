# Locating a rational witness across cubic determinant layers

For an odd semiprime $n=pq$ with distinct primes, assume $p<q$, $p\ge\sqrt n/2$ and $3\nmid n$. A primitive fraction $s/h$ with $h>0$ is a *local witness* for a public residue $R$ if $1<\gcd(s-Rh,n)<n$. The cubic construction gives an exact formula for three such targets. A single witness in a skew window of half-width $U$ and denominator bound $V$ can be recovered in polynomial bit time when $UV=O(n^{1/4})$. Two witnesses for opposite primes in the same square window allow a different, certified search at $U=V=\lfloor n^{1/6}\rfloor$. This second search has an explicitly reported exceptional case. Neither theorem supplies such witnesses on arbitrary inputs. [Previous edge construction](shanks-edge-localization.md) · [Implementation](shanks_rational_windows.py)

## The three targets and the actual edge positions

Use $t=(n^5-3)/2$, $\theta^3=t\theta^2+(t+3)\theta+1$ and the public roots $\mathcal R=\{1,-2,-1/2\}$ modulo $n$. For a primitive auxiliary generator $w=a+b\theta$ with $m\mid F=N(w)$ and $\gcd(m,n)=1$, use the signed integer $u=F/m$. Write
$$
 L_\rho=a+b\rho,\qquad T_\rho=\prod_{\lambda\ne\rho}L_\lambda,\qquad
 R_\rho=T_\rho/m\pmod n.
$$
All rational denominators here are invertible modulo $n$. The earlier ideal calculation identifies its planar lattice with $ad-bc=0\pmod {|u|}$. Every pair of integers $(s,h)$ gives an actual lattice point $(c,d)=(as-uh,bs)$. Since $F\equiv\prod L_\rho\pmod n$,
$$
 m(c+d\rho)\equiv m L_\rho(s-R_\rho h)\pmod n.
$$
A unit $L_\rho$ preserves the gcd exactly. A proper gcd of a coefficient is already a factor. A reading with $L_\rho=0\pmod n$ is omitted in this chart. For the converse take any lattice point with $ad-bc=ku$. Then $m b(c+d\rho)\equiv mL_\rho(d-k R_\rho)\pmod n$. With $b$ a unit this covers every determinant layer. If $n\mid b$, primitivity makes $a$ a unit and the alternative formula is $ma(c+d\rho)\equiv m L_\rho(c+k\rho R_\rho)$. The two formulas follow by multiplying out the signed determinant.

One can also read off the three progressions on the primitive tangent itself. Set
$$
 V=(-b^2,\ a^2+tab-(t+3)b^2),\qquad
 \Lambda(X)=aX+b(tX-X^2).
$$
The cubic relation gives $V(\theta)=w(\theta)\Lambda(\theta)$ and $\det(w,V)=F$. For the degree-one auxiliary ideal $(m,\theta-r)$ one has $\gcd(b,m)=1$, since any prime dividing $b,m$ also divides $a$. Choose $e=-V_2/b\bmod m$ so $V+e w$ vanishes coordinatewise modulo $m$. Then $v=(V+ew)/m$ is integral, $\det(w,v)=u$, and every point in this determinant layer is $v+jw$. At a unit reading the dividing positions are exactly
$$
 j\equiv -(e+\Lambda(\rho))/m\pmod p\quad\text{or}\quad\pmod q.
$$
The values of $\Lambda$ at the three roots are $a-5b/2,-2a-b,(-a+b)/2$ modulo $n$. A finite edge restricts $j$ to its actual segment. The layer of opposite orientation uses $-v$.

There is a constraint on copying local information across the three readings. When $b,F$ are units modulo $n$, the three targets are the images of $\rho$ under the same invertible fractional linear transformation $\rho\mapsto u/(a+b\rho)$. In particular $R_\rho-R_\lambda=(\lambda-\rho)b L_\mu/m$, for the third root $\mu$. Each difference is a unit. A primitive fraction cannot agree with two of these targets at the same input prime. A common local signal across readings would therefore require a change of the rational witness or a change of the prime. The repetition mechanism in the finite-field transfer requires precisely such a shared signal. [Earlier transfer analysis and primary sources](rh-multiplicity-transfer.md)

## One hidden prime and an arbitrary rational center

Take rational $\alpha,U$ with $U>0$, and an integer $V\ge1$. The window is
$$
 |s-\alpha h|\le U,\qquad 1\le h\le V,\qquad \gcd(s,h)=1 .
$$
The input consists only of $n,R,\alpha,U,V$. For odd $d=2m_0+1$ homogenize to degree $k=d-1$ the standard Coppersmith rows $n^{m_0-i}(x-R)^i$ for $0\le i<m_0$ and $x^j(x-R)^{m_0}$ for $0\le j\le m_0$. Each resulting $G(s,h)$ vanishes modulo $\ell^{m_0}$ at every primitive solution of $s=Rh\pmod\ell$, for $\ell=p$ or $q$. Substitute $(s,h)=(UX+\alpha VY,VY)$ in coefficient space. The substitution has determinant $(UV)^{d(d-1)/2}$ on homogeneous forms. It is triangular even when $\alpha$ has a large denominator. Clearing the linear substitution by one integer $E$ scales every row by $E^k$. The resulting lattice determinant is
$$
 E^{kd} n^{m_0(m_0+1)/2}(UV)^{d(d-1)/2}.
$$

At the desired point $X=(s-\alpha h)/U,Y=h/V$ both coordinates have absolute value at most one. With $L=\lfloor\sqrt n\rfloor/2$ rounded down, the LLL norm bound times $\sqrt d$ is strictly below $E^k L^{m_0}$ whenever the existing exact integer inequality holds with radius $UV$. The associated integral polynomial must vanish at the desired rational point. Factor the reduced row at $Y=1$ over $\mathbb Q$. For each rational linear root $z$ recover the reduced fraction $s/h=\alpha+(U/V)z$ and check its bounds and gcd. The coefficient scale $E$ cancels from the inequality. It contributes its bit length to the lattice entries. There is no independence assumption on two output polynomials.

The prior bound with $d=O(\log n)$ permits $UV\le\lfloor n^{1/4}\rfloor/16$ for sufficiently large $n$. For any fixed larger constant, divide $h$ into dyadic bands $M\le h\le M' <2M$. The slopes in one band lie within $U/M$ of $\alpha$. Cover that slope interval by intervals of radius $u/M'$ with $u=\min(U,\lfloor n^{1/4}\rfloor/(16M'))$, adjusting rounding by using the prior integer block radius. Each subinterval becomes a new skew window with width $u$ and denominator bound $M'$. Keeping only results in the original band gives the requested list. The number of calls is $O(1+\log V+UV/n^{1/4})$. Rational arithmetic, LLL on a matrix of rank $O(\log n)$, polynomial factorization over $\mathbb Q$, and gcds have polynomial bit complexity in the encoded inputs. The finitely many small moduli below the asymptotic cutoff can also be factored directly. This includes fractional widths below one and centers with denominators much larger than $n$. [Earlier exact parameter calculation](shanks-edge-localization.md) · [Coppersmith](https://research.ibm.com/publications/small-solutions-to-polynomial-equations-and-low-exponent-rsa-vulnerabilities) · [Howgrave-Graham](https://cr.yp.to/bib/2001/howgrave-graham.pdf) · [Lenstra, Lenstra and Lovász](https://doi.org/10.1007/BF01457454)

## Two distinct local witnesses extend the searchable scale

Let $H$ be a positive integer and set $U=V=H$. Suppose $s_1/h_1$ gives gcd $p$ and $s_2/h_2$ gives gcd $q$. Their primitive product polynomial
$$
 G(X)=(h_1X-s_1)(h_2X-s_2)=AX^2+BX+C
$$
satisfies $G(R)=0\pmod n$. The coefficients of $G(X+\alpha)$ have absolute bounds $(H^2,2H^2,H^2)$. This is one full-modulus lattice of rank three and index $n$ with a known basis $(1,0,-R^2),(0,1,-R),(0,0,n)$ in descending coefficient order. The rational shear of its coefficients has determinant one.

Reduce the sheared lattice with LLL, clearing denominators. In unscaled units let $l_i$ denote the lengths of its three Gram–Schmidt vectors. Choose a positive integer cutoff $K$, for example the bit length of $n$. If every $l_i\ge H^2/K$, enumerate vectors of norm at most $\sqrt6 H^2$ by exact backwards Gram–Schmidt enumeration. At every level the interval for the next integer has length at most $2\sqrt6 K$. Complexity is $O((1+K)^3)$ nodes and polynomial bit work per node. Undo the shear. Keep primitive polynomials within the coefficient bounds, test for two distinct rational roots by the integer discriminant, and check both fractions and gcds. Finding a pair gives a factor. Exhaustion certifies that no such pair exists. A smaller $l_i$ returns the explicit status *crowded*. A canceled whole-modulus reading cannot satisfy the two proper-gcd checks. [Fincke and Pohst](https://doi.org/10.1090/S0025-5718-1985-0777278-8)

For a uniform $R\bmod n$ and fixed $\alpha$, the probability of the crowded outcome is
$$
 O\!\left(\frac{(1+H^2/K)^3}{n}\right)
$$
provided $2H^2/K<p$. Indeed the LLL inequalities give $l_1\le 2\min_i l_i$ in dimension three with the reduction parameters used here. Crowding implies a nonzero integral polynomial with all three shifted coefficients of magnitude $<2H^2/K$. In order $A,B,C$, the allowable interval for each next integer has length $4H^2/K$ once the previous ones are specified. The polynomial cannot reduce identically to zero at $p$ or $q$. If all original coefficients are divisible by that prime, the bound first forces $A=0$, then $B=0$, then $C=0$, regardless of the denominator of $\alpha$. Each remaining polynomial has at most four roots modulo $n$ by CRT. A union bound proves the estimate. Thus at $H=\lfloor n^{1/6}\rfloor$ the input-verifiable search normally decides the paired promise on a uniform target. This probability is unconditional on the presence of a pair. For fixed $\alpha$, a pair is itself rare on a uniform target, with probability $O((1+H^2)^2/n)$ by counting pairs of fractions and applying CRT. Selection using the input must increase the frequency of paired witnesses while preserving efficient enumeration.

The repository's earlier $n^{1/3}$ reconstruction uses the digits of a known rational base of specific height. The coefficient-lattice test here works at arbitrary residues and real shears, with a separate test of whether enumeration is affordable. The published error-tolerant rational reconstruction literature treats a single fraction surviving enough modular images. The homogeneous one-prime proof above uses an unknown balanced divisor. The paired proof allows different fractions at the two primes. Herrmann and May study general linear equations modulo divisors, where separating multivariate integer solutions introduces an additional issue. A single homogeneous binary form in the first decoder and a direct integer discriminant in the second permit exact tests here. [Repository rational-base result](shanks-mixed-slopes.md) · [Full-modulus rational reconstruction in this repository](short-rational-relations.md) · [Böhm, Decker, Fieker and Pfister](https://doi.org/10.1090/mcom/2951) · [Herrmann and May](https://iacr.org/archive/asiacrypt2008/53500412/53500412.pdf) · [Welsh on roots and ideal lattices](https://arxiv.org/abs/2008.00538)

## Where existence is guaranteed

The lattice $\Gamma_\ell(R)=\{(s,h):s=Rh\pmod\ell\}$ has covolume $\ell$. The symmetric parallelogram $|s-\alpha h|\le U$, $|h|\le V$ has area $4UV$. If $UV>q$ it contains a nonzero point at each hidden prime by Minkowski. When $U,V<p$ a horizontal nonzero local point is impossible, and dividing by the coordinate gcd preserves the congruence because that gcd is at most $|h|<p$. If the same body has no nonzero point of $\Gamma_n(R)$, both primitive points have proper gcds. The latter condition has a public sufficient certificate. Scale the two axes to the same width, reduce a basis of $\Gamma_n(R)$ and check that every Gram–Schmidt length exceeds the radius of the circumscribed disk. Any nonzero vector has norm at least the Gram–Schmidt length of its last nonzero coefficient. This certifies two distinct witnesses at $UV=O(\sqrt n)$ without producing either. Existence can even be arranged without a cubic class, by taking $R-\alpha=\lfloor\sqrt n\rfloor$ and $U=V$ just above $\sqrt q$ using the public upper bound for $q$. At those widths $|s-\alpha h|<\lfloor\sqrt n\rfloor$ and $|s-Rh|<n$ exclude every nonzero full-modulus point for sufficiently large $n$.

For fixed $\alpha,U,V$ and uniform $R$, at most $1+4UV$ primitive fractions occur in the window. Sort their vectors by slope. Each consecutive pair and the origin bound a triangle of area at least $1/2$; the triangles have disjoint interiors in the upper half-parallelogram. A fraction with denominator divisible by $\ell$ cannot be a local root at $\ell$. Every other fraction fixes one residue of $R$ there. A single local hit therefore has probability at most $(1+4UV)(1/p+1/q)$, while a full-modulus point with primitive coordinates has probability at most $(1+4UV)/n$. For $U,V<p$ a nonprimitive full-modulus point reduces to a primitive one in the same window. With $UV$ just above $q$ most uniform targets thus have both proper hits. With $UV=O(n^{1/4})$ even a polylogarithmic number of fixed windows rarely contains one. The cubic targets and their natural shears can be dependent, so this counting argument alone does not settle them.

## Forcing a pair with the square root of the input

Take $M=\lfloor\sqrt n\rfloor$, $R=M$ and center zero. There is an exact transfer from one prime to the other. Set
$$
 D=\begin{pmatrix}M&n-M^2\\1&-M\end{pmatrix},\qquad D^2=n I.
$$
If $s=Mh-pk$, then $D(s,h)/p=(qh-Mk,-k)\in\Gamma_q(M)$. Conversely $D/q$ returns to $\Gamma_p(M)$. Both maps enlarge the square norm by at most an absolute constant on balanced inputs, since $0<n-M^2\le2M$. In the small square, $h$ and $k$ are nonzero for a proper witness; changing sign and dividing out any common content gives the corresponding primitive fraction. In a constant enlargement with $H=o(\sqrt n)$ there are no nonzero full-modulus vectors. This operation proves that a single small local witness entails a pair. The transfer calls for division by a hidden prime and supplies an existence theorem.

At this same phase the enumeration certificate necessarily fails asymptotically at $H=\lfloor n^{1/6}\rfloor$, $K=\operatorname{poly}(\log n)$. Indeed every bounded quadratic candidate satisfies
$$
 (M^2-n)A+MB+C=0 .
$$
The expression is divisible by $n$ and has magnitude $O(\sqrt n H^2)<n$. Conversely all integer polynomials in this plane vanish at $M$ modulo $n$. The lattice of the plane has covolume $\|(M^2-n,M,1)\|=O(\sqrt n)$, since its normal is primitive. Planar Minkowski gives a nonzero polynomial of norm $O(n^{1/4})$, below $H^2/K$ for all sufficiently large $n$. In any basis the minimum Gram–Schmidt length is at most the shortest-vector length. The discriminant test on the plane reduces exactly to
$$
 (B+2MA)^2-4nA^2=\text{a square}.
$$
This belongs to the Fermat–Lehman difference-of-squares family with square multiplier $A^2$. Lehman's algorithm allows a broader multiplier search. The repository has separately analyzed its range and the cost of enumerating related tests. The certificate failure here describes the specific quadratic enumeration test; a different way of searching the pencil could still matter. [Lehman, *Factoring Large Integers*, §§1–2](https://doi.org/10.1090/S0025-5718-1974-0340163-2) · [Repository comparison](../../notes/cycloharvey_results.md) · [Hittmeir on Lehman's method](https://publications.sba-research.org/publications/042021_Hittmeir_A%20time-space%20tradeoff%20for%20Lehman%27s%20deterministic%20integer%20factorization%20method.pdf)

This phase also has a direct coverage bound despite depending on $n$. Fix a prime $p\in[P,2P]$ and let $q$ vary over primes in that band. Having $|Mh-kp|\le H$, $1\le h\le H\le P/8$, implies
$$
 |h\sqrt{q/p}-k|\le 2H/P .
$$
For each $h$ there are $O(h)$ possible $k$. Each confines $q$ to an interval of length $O(H/h)$ by squaring and using $q/p\in[1/2,2]$. Even counting all integers $q$ gives $O(H^2)$ candidates per $p$. Interchanging the two primes gives the same bound. At $H=O(n^{1/6})$ the success fraction on the dyadic prime-pair cohort is at most $O(H^2\log P/P)=n^{-1/6+o(1)}$, even granting free exhaustive search in each window.

### Why other bounded linear transfers also create a plane

There is a general obstruction to combining this type of amplification with the uniform-target enumeration estimate. Let an integral matrix $D$ send $\Gamma_p(R)$ into $p\Gamma_q(R)$ and $\Gamma_q(R)$ into $q\Gamma_p(R)$. Let $S(s,h)=(s-\alpha h,h)$ and suppose every entry of $SDS^{-1}$ has magnitude $O(\sqrt n (\log n)^c)$ for fixed $c$. Modulo each prime, $D$ kills the line generated by $(R,1)$ and its image lies in that line. For the image statement use the other inclusion and surjectivity of the other-prime lattice modulo this prime. Its trace vanishes modulo $n$, and the real size bound gives trace zero over the integers for sufficiently large $n$.

Write $D=(d,e;f,-d)$ in row order. Then $d=Rf$ and $e=-R^2 f$ modulo $n$. A proper gcd of $f,n$ gives a factor. If $n\mid f$, the bound on the unchanged lower-left entry gives $f=0$; the bounds on the diagonal and then the upper-right entry give $D=0$. In the remaining case $f$ is a unit. Every integer solution of $-e A+dB+fC=0$ therefore gives a polynomial in the modular search lattice. The normal of this plane after the coefficient shear $G(X)\mapsto G(X+\alpha)$ is
$$
 (-e-2d\alpha+f\alpha^2,\ d-f\alpha,\ f).
$$
These are signed entries of $SDS^{-1}$. The coefficient shear has determinant one. Its restriction to the original integer plane changes the covolume to the length of the displayed normal divided by $\gcd(d,e,f)$, as follows by transforming the cross product of an integral plane basis. It is $O(\sqrt n(\log n)^c)$, even for rational shears with large denominators. Minkowski again supplies a nonzero shifted coefficient vector of length $O(n^{1/4}(\log n)^{c/2})$. This forces the same crowded outcome at $H\asymp n^{1/6}$. Polynomial changes of the witness and other methods for searching the resulting pencil are outside this statement.


In fact every such transfer gives a difference of squares with a small additional multiplier. Write $D^2=(d^2+ef)I=k n I$. Divisibility by $n$ follows from the two congruences, and invariance of the determinant under $S$ gives $|k|=O((\log n)^{2c})$. On the shifted coefficient box at $H\asymp n^{1/6}$ the pairing with the transformed normal is $O(\sqrt n(\log n)^c H^2)<n$. It is a multiple of $n$ for every modular candidate, so every candidate lies in the plane. For its discriminant $\Delta=B^2-4AC$, substituting $fC=eA-dB$ gives
$$
 (fB+2dA)^2-f^2\Delta=4kn A^2.
$$
A rational split thus requires the difference of two integer squares to equal $4kn A^2$, with extra congruence and size restrictions. Negative $k$ interchanges the roles of the squares. If $k=0$ the image of the nonzero matrix lies entirely on the rational line spanned by $(d,f)$, whose primitive direction reduces to the full-modulus target because $f$ is a unit. That degenerate transfer only produces a global direction after primitive reduction. For $k\ne0$, choosing a more elaborate bounded linear transfer can change the admissible multipliers and congruences. It preserves the underlying square-discriminant problem.


The existence of a transfer of any specified norm can itself be decided in polynomial bit time. Reduce the lattice of triples $(f,d,e)$ generated by $(1,R,-R^2),(0,n,0),(0,0,n)$ in the norm of $(f,d-\alpha f,e+2\alpha d-\alpha^2f)$. The nonzero shortest vector can be found exactly after LLL. Enumerate up to the length of its first reduced row. In dimension three every Gram–Schmidt length is at least half that length, so the enumeration has a constant number of nodes. This also gives a public test when the phase and the center were chosen dependently.

For a uniform residue and fixed shear, the fraction admitting any such transfer with $f$ a unit and norm $O(\sqrt n(\log n)^c)$ is at most $n^{-1/2+o(1)}$. Subtract the integer part of the shear from $R$ and conjugate the matrix by the same integral shear. Its entries are now all $O(\sqrt n(\log n)^c)$, since the remaining fractional shear is bounded by one. Enumerate the $n^{1/2+o(1)}$ choices for $d$ and $O((\log n)^{2c})$ choices for $k$. For each, $ef=kn-d^2$. A nonzero right side has $n^{o(1)}$ signed divisor choices by the divisor bound, and $d/f$ fixes $R\bmod n$. If $kn=d^2$, squarefreeness implies $n\mid d$, hence $d=k=0$ at the stated size. Then $f$ a unit forces $R=0$ in these coordinates. This count includes degenerate transfers. It also allows an arbitrary bounded fractional shear selected after seeing $R$, once the integer part is fixed.

## Checks, inputs and remaining gap

The harness checks 630 cubic substitutions and 2,301 integral reciprocity and discriminant identities. Another 2,820 checks vary the entries of the transfer matrix and test the general identity for positive, zero and negative multipliers. One hundred small comparisons against direct enumeration included 22 nonempty single-witness windows and five paired splits. An additional 32 full comparisons exercised LLL directly at a rational center with a large denominator, including 16 nonempty windows. All agreed. On planted 127-bit and 255-bit moduli, the one-witness LLL search recovered the hidden factor using both an ordinary skew square and a window of width below one. The paired search recovered both planted fractions on the first attempt at side lengths 2,353,973 and 6,219,777,023,950. The public square-root phase produced the predicted crowded status on both inputs.

For the native experiment use the previous six semiprimes in the 32-bit cohort and six fresh products in each of three additional cohorts, with primes generated at half the indicated bit size. Each public run uses the first split auxiliary prime drawn with seed $81173+n$ and the binary representative, followed by all three unit readings. For each reading the two centers are zero and the ordinary rational lift $T_\rho/m$. There are 36 windows per cohort. The single-witness square has side bound $\lfloor n^{1/8}\rfloor$, the paired square $\lfloor n^{1/6}\rfloor$, and the large square $1+\lfloor\sqrt{2\lfloor\sqrt n\rfloor+2}\rfloor$. Here “side bound” means $|s-\alpha h|\le H$, $0<h\le H$. The independent single-witness reference check uses fixture factors only after the public search, to enumerate the two local lattices directly.

| Cohort | Native large windows certified to contain both witnesses | Single-witness windows with a split | Paired windows certified empty | Uniform control paired windows certified empty |
|---|---:|---:|---:|---:|
| 32 | 36/36 | 0/36 | 36/36 | 288/288 |
| 48 | 36/36 | 0/36 | 36/36 | 288/288 |
| 64 | 36/36 | 0/36 | 36/36 | 288/288 |
| 96 | 36/36 | 0/36 | 36/36 | 288/288 |

Exact shortest-vector searches in the transfer lattice excluded every transfer of norm at most $3\sqrt n$ in all 144 native windows. The floors of the minimum length divided by $\sqrt n$ within the four cohorts were 10, 95, 478 and 9,618, respectively. Twenty exhaustive small comparisons independently checked the transfer minimum routine.

These data put the failure before enumeration on these native inputs. Neither of the proposed smaller windows contained the required witness arrangement. The theorem for uniform residues supplies no bound on all possible input-dependent cubic centers. A general factoring algorithm would still need to construct effective small windows for arbitrary inputs, or efficiently split the structured pencil in a region where local witnesses are guaranteed. The latter task already contains a classical difference-of-squares search in the explicit transfer above.

With python-flint and SymPy, run the following from the repository root. The reference factors are confined to fixture generation, assertions and labeled comparison counts. The public decoder interfaces are in the separate implementation module. [Reproduction harness](check_shanks_rational_windows.py) · [Earlier input cohorts](shanks-determinant-experiment.md)

```sh
run=experiments/polylog_factoring_2026_11_27
PYTHONPATH=. python "$run/check_shanks_rational_windows.py" --cohort
```
