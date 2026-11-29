# Which matrix Fourier coefficients retain a factor?

The primitive determinant character in the Lean inventory makes the transform vanish at every singular frequency. Replacing the weight by the indicator of invertible matrices gives a factor-bearing coefficient at a *public* singular frequency. Over a quadratic algebra, even two unit counts taken only modulo the input expose a factor. The formulas identify exactly which arithmetic the aggregate would have to compute. Pointwise access to the ordinary frequencies of the related quadratic cone can already be simulated by gcds. [Lean determinant-character identity](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/src/Lib/General/Analysis/FiniteFourier.lean#L153-L168)

## Principal determinant character

Let $N=pq$ for distinct odd primes, $R=\mathbb Z/N$, $m\ge1$, and
$$F_m(Y)=\sum_{X\in GL_m(R)}\exp(2\pi i\,\mathrm{tr}(YX)/N).$$
Write $r_s=\operatorname{rank}(Y\bmod s)$. The finite-field formula of Li and Hu and the Chinese remainder theorem give
$$
F_m(Y)=\prod_{s\in\{p,q\}}(-1)^{r_s}s^{\binom m2}
                   \prod_{j=1}^{m-r_s}(s^j-1).
$$
The CRT changes each local additive character by a unit scalar, which leaves this formula invariant. One way to derive the local formula uses the Lean subspace sum. Expand the invertibility indicator as $\sum_{W\le\ker X}(-1)^{\dim W}s^{\binom{\dim W}{2}}$. Additive orthogonality leaves exactly the subspaces containing $\operatorname{im}Y$, each with inner sum $s^{m(m-\dim W)}$. The finite $q$-binomial theorem evaluates the remaining product. The local matrix formula and the general practice of assembling matrix Gauss sums over $\mathbb Z/N$ are established prior work. The factoring deductions below apply those results. [Li–Hu, Theorem 2.1](https://arxiv.org/abs/1105.4513) · [Hu–He–Meng–Li](https://arxiv.org/abs/1805.09729) · [Lean subspace identity](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/src/Lib/General/Combinatorics.lean#L89-L99)

For the public frequency $\operatorname{diag}(I_{m-h},0_h)$, put $U_h=F_m/N^{\binom m2}$. Both local ranks coincide and
$$U_h=\prod_{j=1}^h(p^j-1)(q^j-1).$$
Thus $U_0=1$ and $U_1=\varphi(N)$, including for a nonzero frequency when $m\ge2$. More generally **every $h\ge1$ allows reconstruction**. Given $s=p+q$, the recurrence $L_0=2,L_1=s,L_j=sL_{j-1}-NL_{j-2}$ gives $p^j+q^j$ and hence the factors $N^j+1-L_j$ of $U_h$. These quantities strictly decrease with $s$ for $2\sqrt N\le s\le N/3+3$. Indeed with $a,b$ the two positive real roots of $x^2-sx+N$, $a^j+b^j=2N^{j/2}\cosh(j\operatorname{arcosh}(s/(2\sqrt N)))$. Bisection on the integer $s$ and the quadratic formula recover both primes. The decoder has bit complexity polynomial in $h,\log N$, including for the larger $O(h^2\log N)$-bit integer products.

Even an absolute error less than $1/(3N)$ in the normalized reading $U_h/N^{h(h+1)/2}$ suffices. Its first factor is $1+(1-s)/N$. The product of subsequent factors is nonincreasing and at least $1-\sum_{j\ge2}(a^{-j}+b^{-j})\ge2/3$ for $a,b\ge3$. Therefore adjacent candidate sums have normalized readings separated by at least $2/(3N)$. Increasing $h$ alone gives little amplification by absolute size. At the truth, the normalized reading stays within $1/(p-1)+1/(q-1)$ of 1 for all $h$. For arbitrary public $Y$, ordinary elimination over $R$, choosing any nonzero entry and testing its gcd before pivoting, either gives a factor or terminates with equal local ranks. In the latter case the displayed $U_h$ describes its entire value up to the known scalar.

## A quadratic algebra gives a modular factor test

Find a unit $D$ with Jacobi symbol $(D/N)=-1$ using the Euclidean algorithm and uniform random trials. Exactly half of the units have that sign. Call the inert prime $p$ and the split prime $q$, in either size order. Set
$$C_D=\#(\mathbb Z/N[t]/(t^2-D))^\times,\qquad C_1=\#(\mathbb Z/N[t]/(t^2-1))^\times.$$
These are zero-frequency principal-character sums. The first algebra has residue factors $\mathbb F_{p^2},\mathbb F_q,\mathbb F_q$ and the second has two split copies at both primes. Hence
$$ C_D=(p^2-1)(q-1)^2,\qquad C_1=(p-1)^2(q-1)^2,\qquad
C_D+C_1=2p(p-1)(q-1)^2.$$
Only $C_D,C_1\bmod N$ are needed. First take $\gcd(C_1,N)$. The larger prime cannot divide $C_1$, so any nonunit gives a proper factor. If $C_1$ is a unit, $\gcd(C_D+C_1,N)=p$. For $N=35,D=2$, the two counts are $864$ and $576$. Their residues $24$ and $16$ have sum $40$, yielding $5$.

Computing just the control $C_1\bmod N$ is already nontrivial. In small examples one can sum the public predicate $\gcd(x^2-Dy^2,N)=1$ over $N^2$ pairs. Uniformly sampling pairs produces a split-side zero divisor with probability $2/q-1/q^2$ and an inert-side zero divisor with probability $1/p^2$. For balanced factors this produces a first gcd hit on the usual order-$\sqrt N$ sampling scale. A fast computation of the *relative count* remains open here. The older project study used a product of split norms in a bounded region, and the induced-character moments already considered a different pair of local Euler factors. [Norm product audit](../../polylog_factoring_2026_11_27/collective-norm-product.md) · [Induced-character moments](../../polylog_factoring_2026_11_27/induced-character-moments.md)

## Removing the unit condition and examining the frequencies individually

The norm-zero cone $C=\{(x,y):x^2-Dy^2=0\bmod N\}$ has $2q-1$ points. Over the inert prime there is just the origin. Over $q$ it is a union of two lines intersecting at zero. For the unnormalized transform with additive character $e_N(ux+vy)$ this gives
$$
\widehat{1_C}(u,v)=-1+q\,\mathbf1_{q\mid v^2-Du^2}
                       +q\,\mathbf1_{q\mid u,\ q\mid v}.
$$
Indeed each orthogonal line contributes $q$, and the shared origin was counted twice. The zero frequency reveals $q$ immediately. Every nonzero frequency can be evaluated from $N,D,u,v$ in polynomial bit time: if $1<\gcd(N,u,v)<N$ factor directly and use the formula. Otherwise the coordinate pair is primitive modulo $N$. Inertness then ensures $p\nmid v^2-Du^2$, so $\gcd(N,v^2-Du^2)$ is 1 or the split prime $q$. In the first case the reading is $-1$, in the second $q-1$. Thus a classical algorithm given an oracle for arbitrary *nonzero* frequencies can simulate it with gcds, including adaptive queries. Extracting the zero-frequency count from a compact expression remains a separate task.

If one multiplies $x^2-D$ on a contiguous range instead, an integer root exists at the split prime with representative between 1 and $(q-1)/2$. Each factor is a unit at the inert prime. A length-$L$ product with $L\ge(q-1)/2$ therefore exposes $q$. The existing square-root-in-$L$ block product applies because the multiplier has fixed degree. Taking $L\asymp\sqrt N$ on balanced inputs leads to $\widetilde O(N^{1/4})$ modular operations; this concrete fallback gives no improvement to general factoring. [Bostan–Gaudry–Schost](https://doi.org/10.1137/S0097539704443793)

## Off-grid buckets with one bit or one trit

Use the representatives $0\le y<N$ and aggregate the cone by this coordinate:
$$B(Z)=\sum_{(x,y)\in C} Z^y=1+2\sum_{j=1}^{q-1} Z^{pj}.$$
Inertness forces both coordinates to be divisible by $p$. For each nonzero $y=pj$ there are two choices of $x$ modulo $q$, and they have unique CRT lifts with $p\mid x$. At zero there is one choice. Thus $G=(B+1)/2$ satisfies $(1-Z^p)G=1-Z^N$. This selects the inert prime consistently across probes; the older cyclotomic evaluations required a symmetric pair of hidden exponents. [Earlier roots-of-unity probes](../../polylog_factoring_2026_11_27/cyclotomic-fekete-probes.md) · [Earlier off-grid evaluation problem](../winding-square-prefix.md)

Let $m$ be a small prime with $m\nmid3N$. Suppose one can count, **only modulo 3**, the points of $C$ in each bucket $y\equiv a\bmod m$. These $m$ trits give $B(Z)$ in $A_m=\mathbb F_3[Z]/(\Phi_m(Z))$. Here $1-Z^N$ and $1-Z^p$ are units, since every root of $\Phi_m$ has exact order $m$ in characteristic 3. Therefore $G$ is a unit. Exactly one $a\in\{1,\ldots,m-1\}$ satisfies
$$(1-Z^a)G=1-Z^N\quad\text{in }A_m,$$
namely $p\bmod m$. Distinct powers of $Z$ can be distinguished by testing the small polynomials, even when $\Phi_m$ is reducible over $\mathbb F_3$. Use auxiliary primes until their product exceeds $N$ and recover $p$ by CRT. Chebyshev's bound on the product of primes gives maximum $m=O(\log N)$; a shared prime with $N$ yields a direct gcd. The decoding cost is polynomial in $\log N$. The same $D$ serves all auxiliary primes.

There is a **one-bit variant** at the price of a second canonical condition. Keep only points whose $x$-representative in $[0,N)$ is even. For every nonzero allowed $y$, its two $x$-representatives are $x_0$ and $N-x_0$, of opposite parity. The origin is retained. Consequently the new bucket polynomial is exactly $G$ over the integers, so **bucket parities alone** give $G$ modulo $(2,\Phi_m)$ for each odd prime $m\nmid N$. The same comparison of $m-1$ small powers recovers $p\bmod m$. Without the even-$x$ condition the unmodified cone polynomial reduces to the constant 1 modulo 2.

Over the complex numbers with $\zeta=e^{2\pi i/m}$, the candidate $G_a=(1-\zeta^N)/(1-\zeta^a)$ has distance at least $\sin^2(\pi/m)$ from every different candidate. This follows by subtracting the two fractions and using $|1-\zeta^N|,|\zeta^a-\zeta^b|\ge2\sin(\pi/m)$ and $|1-\zeta^a|,|1-\zeta^b|\le2$. Thus absolute error below half that separation suffices. A constant-size *coefficient alphabet* is already sufficient in the finite-ring version.

The difficult operation is now quite specific: counting these canonical residue buckets from $N,D$. A complete lift from modulus $N$ to $mN$ destroys the distinction: by CRT every point has exactly $m$ lifts with $y$ in *each* fixed class modulo $m$ when both coordinates are lifted and only the original norm equation modulo $N$ is imposed. Weighting all these lifts by $\zeta^y$ sums to zero. Likewise the Lean roots-of-unity projection describes the bucket sum after evaluations are available. Inspecting the nearest native Fourier frequencies only encounters the usual spike when $q$ divides the frequency. Stepanov's local multiplicity count gives a related constraint on an explicit polynomial spike mask: over $\mathbb F_q$, a polynomial equal to 1 at zero with zeros of multiplicity $E$ at every *nonzero* element must have degree at least $E(q-1)$, simply by the coprime linear factors. This concerns degree; a compact circuit can have large degree. No polylogarithmic evaluator for the canonical buckets was obtained. [Lean roots-of-unity projection](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/src/Lib/CM/FormalGroup/IntegralParameter.lean#L389-L396) · [Lean multiplicity count](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/src/New/UpperBound/ElementaryDivisors/RootLemma.lean#L55-L67)

[Executable check](fourier_check.py) uses exact cyclotomic polynomial remainders to validate 70 complete $2\times2$ matrix Fourier sums and 2,980 cone Fourier sums. It verifies the two-count modular decoder on all 21 products of distinct primes from 3 through 19, and the monotone decoder at four choices of corank per product. Using 71 off-grid readings with coefficients reduced modulo 3, it recovers the inert factor in all 21 cases. It independently recovers the same factors with 66 off-grid parity readings on the even-$x$ half. The check supplies the bucket oracle by brute-force public enumeration. The known factorizations supply independent expected values and some deliberately nonprimitive frequency fixtures.
