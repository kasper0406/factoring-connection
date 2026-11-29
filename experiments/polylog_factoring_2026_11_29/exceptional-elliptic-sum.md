# Computing the two exceptional elliptic contributions over an unfactored modulus

For a balanced semiprime, the exact derivative coefficient can be computed using a public binomial row and a short integral whose denominators are all units. This still costs roughly the derivative order. A simpler scalar retains the elliptic ordinarity information and admits a factor-independent block algorithm using roughly the square root of that order. Two evaluations on quadratically twisted curves also separate two ordinary primes. This gives a randomized equivalence between computing the simpler scalar on smooth public curves and factoring balanced semiprimes. The direct block evaluator reaches the Pollard–Strassen scale. The existing general factoring bound is stronger. [Previous coefficient and CM reduction](single-derivative-literature.md) · [Earlier two-determinant factor search](elliptic-determinants.md) · [Harvey–Hittmeir](https://doi.org/10.1090/mcom/3708)

Subsequent work gives a simpler exact evaluator on Legendre curves and quantifies how much error can be tolerated across several random curves. [Exact evaluator and formula bounds](exact-trace-acceleration.md) · [Unsigned estimates and character sums](relaxed-trace-evaluation.md) · [Multi-curve decoding proof and experiments](joint-trace-precision.md)

Assume $N=pq$ with distinct primes $5\le p<q<2p$. At $q=2p-1$, $8N+1=(4p-1)^2$ gives a public factor test. Otherwise the largest even $m\le\sqrt{2N}$ satisfies $q<m<2p$. Let $E:y^2=x^3+Ax+B$ have good reduction at both primes, let $u$ be a public coordinate and write

$$
c_i=[t^i](1+At^4+Bt^6)^{-1/2},\qquad
L(t)=\sum_{i\ge0}c_i\frac{t^{i+1}}{i+1},\qquad
C(u)=N[z^m]\frac1{\wp(z)-u}\pmod N .
$$

Here $c_i$ have only powers of 2 in their denominators. The preceding report proves that the scaled coefficient is integral at both primes and has the same gcd with $N$ as the original order-$(m-1)$ elliptic derivative.

## The exact coefficient from public inputs

Form two polynomials over $\mathbb Z/N$,

$$
I(t)=\sum_{i=0}^{m-2}\binom N{i+1} c_i t^i,\qquad
U_0(t)=\sum_{i=0}^{m/2-1}\frac{c_i}{i+1}t^i .
$$

Every denominator of $U_0$ is less than $p$. In $I$, a binomial with $k=i+1$ coprime to $N$ vanishes, by $k\binom Nk=N\binom{N-1}{k-1}$. At $k=s\in\{p,q\}$, $\binom{N-1}{s-1}\equiv1\pmod s$, so $\binom Ns\equiv N/s\pmod N$. Since $m<2p$, these are the only possible surviving terms. Thus $I$ equals the two exceptional terms of the previous report. Once it is multiplied by another series, computing through degree $m-2$ needs that series only through degree $m-p-1<m/2$. Substitution into the first-order expansion gives

$$
C(u)=-2[t^{m-2}]\,I(t)\,(1-ut^2)^{-2}\,U_0(t)^{-m-1}\pmod N.
$$

This formula takes $N,A,B,u,m$ as inputs. Compute the binomial row by truncated binary powering of $1+t$, the $c_i$ by inverse square root with constant term 1, and the remaining powers by ordinary series arithmetic. It requires no division by a nonunit or search for exceptional indices. Truncated powering costs $O(M(m)(\log N+\log m))$ ring operations, supplemented by $O(m)$ inversions of public units. For $m\asymp\sqrt N$, the overall bit cost is quasi-linear in $m$ up to logarithms. The implementation uses dense arrays. The sparsity of the result $I$ does not make its current construction cheap. The unweighted binomial prefix and its evaluation at integer points were already in the repository. Here the binomial prefix selects the correct elliptic coefficients and the low integral transfers them to the exact requested value. [Earlier unweighted prefix](../polylog_factoring_2026_11_27/quadratic-chirp.md#integer-evaluations-in-the-first-window) · [Binomial residues over a composite modulus](https://math.colgate.edu/~integers/h44/h44.pdf) · [Implementation](exceptional_elliptic_sum.py)

## A shorter sum still detects the local elliptic behavior

Evaluate $I$ at 1, giving $G$, or equivalently take the following truncated elliptic integral scaled by $N$:

$$
G= N\sum_{i=0}^{m-2}\frac{c_i}{i+1}
  \equiv q\,c_{p-1}+p\,c_{q-1}\pmod N .
$$

For a prime $s\mid N$, $c_{s-1}$ is the Hasse invariant in the chosen coordinates. To see this, replace the power $-1/2$ in its definition by $(s-1)/2$ through degree $s-1$ in characteristic $s$. This is valid by squaring and using Frobenius. Since $1+At^4+Bt^6=t^6f(t^{-2})$ with $f=x^3+Ax+B$, the desired coefficient equals $[x^{s-1}]f(x)^{(s-1)/2}$. Summing $f(x)^{(s-1)/2}$ over $\mathbb F_s$ shows it equals the trace $a_s=s+1-\#E(\mathbb F_s)$ modulo $s$. In particular $G$ computes $q a_p+p a_q\pmod N$. A supersingular prime divides $G$, and an ordinary prime misses $G$. [Formal groups and invariant differentials of elliptic curves](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/10F59C4187A93107EA3F2A80BA73EA0A/S0004972715000295a.pdf/div-class-title-formal-groups-and-invariant-differentials-of-elliptic-curves-div.pdf)

The link with the requested scalar can be made local. Put $s=p$ or $q$ and $P_j$ for the odd integral derivative polynomial in the previous report. In this window $P_{m-1}=c_{s-1}P_{m-s}$ modulo $s$, by $D^s=c_{s-1}D$. Wilson's theorem gives $m!/N\equiv -(m-s)!/(N/s)\pmod s$. Therefore

$$
C(u)\equiv -(N/s)c_{s-1}\,P_{m-s}(u)/(m-s)!\pmod s.
$$

In particular $\gcd(G,N)$ divides $\gcd(C(u),N)$ for every $u$. A mixed ordinary/supersingular CM curve gives a proper gcd from $G$ deterministically. At an ordinary prime the additional residual derivative can vanish for a particular $u$. For $N=391$, $E:y^2=x^3-35x-98$, $m=26$, $u=0$, the exact value is $C(0)=0$ and $G=136$ exposes 17. At $N=187$, $m=18$, $u=0$, the two residues 136 and 68 both expose 17.

## Square-root computation of the truncated integral

Set $a_j=c_{2j}$ for this paragraph only, $a_0=1$, $a_{-1}=a_{-2}=0$, and $S_j=\sum_{i=0}^j a_i/(2i+1)$. From $(1+Ax^2+Bx^3)^{-1/2}$ one obtains by differentiation

$$
2j\,a_j=-2A(j-1)a_{j-2}-B(2j-3)a_{j-3}.
$$

Use the state $(a_{j-1},a_{j-2},a_{j-3},S_{j-1})$. With $e=2j+1$, $d=2je$, $v=-2A(j-1)$, $w=-B(2j-3)$, the numerator matrix of its update is

$$
M(j)=
\begin{pmatrix}
0&ev&ew&0\\
d&0&0&0\\
0&d&0&0\\
0&v&w&d
\end{pmatrix}.
$$

Multiply the matrices for $j=1,\ldots,(m-2)/2$ modulo **$N^2$**. On the starting column $(1,0,0,1)$ the final numerator $Y$ in the last slot represents $D S_{(m-2)/2}$, where $D=\prod_j d=(m-1)!$ is also the bottom-right product entry. Because $q<m<2p$, $D$ contains each hidden prime exactly once. The canonical representative of $D\bmod N^2$ can be divided by the public $N$ to obtain the unit $D/N\bmod N$. Return $Y(D/N)^{-1}\bmod N$. This cancels the bad denominators simultaneously. No prime labels or intermediate-factor searches enter the product.

Construct the matrix polynomial for a block of $\lfloor\sqrt{(m-2)/2}\rfloor$ consecutive steps by balanced multiplication. Its degree is $O(\sqrt m)$ because the step degree is fixed. Evaluate its entries at the consecutive block starts using a monic subproduct/remainder tree, multiply the numeric matrices and append the short tail. This uses $\widetilde O(\sqrt m)$ ring operations on $O(\log N)$-bit residues and $\widetilde O(\sqrt m)$ space. This applies the established polynomial-matrix product technique to this particular elliptic integral with its public normalization. The code currently implements the scalar-coefficient case. [Bostan–Gaudry–Schost](https://specfun.inria.fr/bostan/publications/BoGaSc07.pdf) · [Related all-primes Hasse–Witt recurrences, Harvey–Sutherland](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/5B804435BD9D57CBCFB1D0C4949D7B36/S1461157014000187a.pdf/computing_hassewitt_matrices_of_hyperelliptic_curves_in_average_polynomial_time.pdf)

## Quadratic twists and the complexity of evaluating G

Choose a public unit $d$ with Jacobi symbol $(d/N)=-1$. The twisted curve with coefficients $(d^2A,d^3B)$ has $c_{2j}^{(d)}=d^j c_{2j}$. Thus its local trace modulo $s$ is multiplied by $(d/s)$, and the signs at $p,q$ are opposite. If both primes are ordinary, $\gcd(G,N)=1$, while $\gcd(G+G_d,N)$ and $\gcd(G-G_d,N)$ recover the two factors. If exactly one prime is ordinary, $G$ itself yields a factor. Both supersingular gives $G=G_d=0$.

For example, given $N=1{,}338{,}943$, the public curve $(-35,-98)$, and $d=3$, the block evaluator returns $G=1{,}317{,}381$ and $G_d=26{,}870$. The gcds of their sum and difference with $N$ give 1,327 and 1,009.

GRH and a CM menu are unnecessary for a randomized reduction using this scalar. Sample a uniform Legendre parameter $\lambda$ and check $\gcd(\lambda(\lambda-1),N)$. Return any proper divisor; retry a wholly singular draw. Translate the smooth curve to short Weierstrass form using $3^{-1}\bmod N$. For the smaller prime $p$, the Legendre Hasse polynomial has degree $(p-1)/2$ and nonzero leading coefficient. At least $p-2-(p-1)/2=(p-3)/2$ parameters are good and ordinary at $p$. If the other fiber is singular on such a draw, the preliminary gcd already splits $N$. Otherwise one or two evaluations of $G$ suffice as above. Uniform residues give a Jacobi-negative unit with probability $\varphi(N)/(2N)$, and nonunit samples can also yield factors. The expected number of trials is bounded absolutely for $p\ge5$. In the other direction, given $p,q$, Schoof's algorithm computes both traces in polynomial time in $\log N$, hence gives $G$. These reductions apply to an evaluator accepting arbitrary smooth public curves on the balanced promise. They do not give a polylogarithmic evaluator. [Schoof](https://pages.cs.wisc.edu/~cs812-1/Schoof85.pdf) · [Earlier Legendre derivative argument](cm-derivative-value.md)

### Relation to counting affine points

The successful twist gcd has a precise connection to prior factoring work. Write $A_E(N)$ for the number of affine point pairs $(x,y)$ modulo $N$ and $T_E=q a_p+p a_q$ as an ordinary integer. By CRT, $A_E(N)=(p-a_p)(q-a_q)=N-T_E+a_pa_q$. For a Jacobi-negative twist the product $a_pa_q$ changes sign. Hence
$$
G+G_d\equiv -\big(A_E(N)+A_{E_d}(N)\big)\pmod N.
$$
The block algorithm computes this combination modulo $N$ without counting points over either prime field. The use of twists to relate composite-modulus point counts to factoring predates this work. Dieulefait and Urroz study factoring given counts on a curve and its twist. Here the input is a curve and the task is evaluating a specific truncated integral from scratch. Also, Hasse's bound gives $|T_E|/N\le2/\sqrt p+2/\sqrt q<1/2$ for $p>64$. On those inputs the centered residue of $G$ is the exact signed integer $T_E$. [Dieulefait–Urroz](https://arxiv.org/abs/1911.11004) · [Schoof on the Frobenius trace](https://pages.cs.wisc.edu/~cs812-1/Schoof85.pdf)

## Can the prefix telescope to a few endpoint values?

On the lemniscatic curve $A=-1,B=0$, the prefix for $G/N$ is the sum of $h_j/(4j+1)$, $h_j=\binom{2j}{j}/4^j$. Allow a further fixed nonzero weight $z^j$ in $h_j$. A single hypergeometric antidifference would have the form $h_jR(j)$ for a rational function $R$. Indeed a hypergeometric antidifference divided by its forward difference is rational. The required identity is

$$
z\frac{2j+1}{2j+2}R(j+1)-R(j)=\frac1{4j+1}.
$$

In characteristic zero the coefficient of $R(j+1)$ is a unit at every point of $-1/4+\mathbb Z$. To supply the right-hand pole, $R$ must have a pole on this orbit. The first and last poles of $R$ on the orbit force two distinct poles of the left-hand side, at the first shifted back one and at the last. The right-hand side has only one. So this particular endpoint formula cannot exist.

There is a finite-characteristic restriction even if $R$ can depend on the prime. Over $\mathbb F_s$ with $s\ge5$ prime and $z\ne0$, let $\alpha=-1/4$, $\beta=-1/2$, $\gamma=-1$ in the field. At $j=\alpha$, either $R(\alpha)$ or $R(\alpha+1)$ has a pole. A pole in the first location propagates backwards and a pole in the second propagates forwards, since at other locations outside $\alpha,\beta,\gamma$ the coefficient is a unit and the right-hand side is regular. For $s=4h+1$ the three positions are $h,2h,4h$ in cyclic order; for $s=4h+3$ they are $3h+2,2h+1,4h+2$, respectively. Either propagation forces at least $h=\lfloor s/4\rfloor$ distinct poles. Any rational solution as an identity of rational functions must have denominator degree at least $h$. This leaves succinct high-degree circuits, other summation mechanisms and algorithms for just the public endpoint open. [Gosper on hypergeometric antidifferences](https://doi.org/10.1073/pnas.75.1.40) · [Chen–Singer on poles under shifts](https://singer.math.ncsu.edu/papers/YAAMA1465.pdf)

## Prior work and verification

The repository already established the unweighted prefix, simultaneous denominator cancellation modulo $N^2$, and the height of formal multiplication by $N$. The results here add the integral elliptic weights, the exact public formula for $C$, the fixed-dimensional block algorithm for $G$, and the quadratic-twist reduction. Doliskani–Narayanan–Schost provide a close precedent for using lifts of Hasse invariants and CM to split polynomial factors over a **given finite field**. I found no integer algorithm in the searched sources that evaluates this first-window elliptic sum in polylogarithmic time. [Earlier prefix and block calculation](../polylog_factoring_2026_11_27/quadratic-chirp.md#evaluating-the-first-window-scalar-with-block-products) · [Earlier formal multiplication](../polylog_factoring_2026_11_27/cartier-paths.md#formal-multiplication-on-the-gaussian-cm-curve) · [Drinfeld-module factoring](https://arxiv.org/abs/1712.00669)

Run `python check_exceptional_elliptic_sum.py --bench` with python-flint. Direct rational derivatives checked 1,332 exact scalar values. Independent point counts checked the bare sum and its twist on 333 curve/semiprime pairs. Among these, 64 pairs had two supersingular primes, 169 had one ordinary prime and 100 had two. The exact and bare gcds differed on 119 of the 1,332 coordinates. The randomized public routine split all 422 tested balanced products with both primes from 5 through 199, including the endpoint square cases. At $N=1{,}500{,}011{,}500{,}021$ and $m=1{,}732{,}056$ a representative scalar block evaluation took 0.30 seconds and the final gcd returned 1,500,007. These are correctness checks and one timing, not a factoring record. [Evaluator](exceptional_elliptic_sum.py) · [Independent checks](check_exceptional_elliptic_sum.py)
