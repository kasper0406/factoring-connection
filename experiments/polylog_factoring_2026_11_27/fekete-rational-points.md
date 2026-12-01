# What a Jacobi polynomial reveals at a rational angle

For $N=pq$ with distinct odd primes, consider the ordinary normalized Jacobi polynomial
$$
 J_N(\theta)=N^{-1/2}\sum_{x=0}^{N-1}\chi_N(x)e(x\theta),\qquad
 \chi_N(x)=(x/N),\quad e(t)=\exp(2\pi i t).
$$
At a small prime order the true cyclotomic log magnitude can distinguish factor residues even after fixing the public product residue. Here we test the same question for $J_N$. The previous repository result compared these functions across translated angles at a *fixed input*. The present comparison fixes the rational angles and varies the input across two specified families. [Earlier Jacobi interpolation and Fourier correlations](cyclotomic-fekete-probes.md) · [Cyclotomic comparator and recovery](cyclotomic-small-roots.md)

## A public series at a rational angle

Let $\ell$ be an odd prime coprime to $N$, $1\le a<\ell$, $c=aN\bmod\ell$, and $\epsilon_N=1$ for $N=1\bmod4$, $i$ otherwise. Then
$$
 J_N(a/\ell)=
 \frac{i\ell\epsilon_N\chi_N(-\ell)(1-e(c/\ell))}{2\pi}
 \sum_{m\ge1}\frac{\chi_N(m)}m
 \left({\bf1}_{m=c\bmod\ell}-\chi_N(-1){\bf1}_{m=-c\bmod\ell}\right).
$$
In particular the terms are accessible using the public Jacobi algorithm. To express the series in $L$-values, use
$$
 \frac1{\ell-1}\sum_{\eta\bmod\ell}
  \overline{\eta(c)}(1-\chi_N(-1)\eta(-1))L(1,\chi_N\eta).
$$
Every product character in this sum is nonprincipal since its restriction at $p$ is nontrivial.

**Derivation.** Interpolate the polynomial from the $N$-grid, where its values are $\epsilon_N\chi_N(j)$. The interpolation sum is
$$
 \frac{\epsilon_N(1-e(c/\ell))}{N}\sum_{j=0}^{N-1}
 \frac{\chi_N(j)}{1-e(a/\ell-j/N)}.
$$
Use $1/(1-e(t))=1/2+(i/2)\cot(\pi t)$; the constant cancels. Put $m=aN-\ell j$. These $m$ range over the class $c\bmod\ell$ in one period $\ell N$, and $\chi_N(j)=\chi_N(-\ell)\chi_N(m)$. The cotangent partial fraction expansion, paired symmetrically over periods, gives the displayed series. Pair positive and negative $m$. The one-sided series converge because the character on each progression has zero mean over $N$ steps.

## Deterministic approximation on balanced families

Let $p,q$ be independently uniform primes in $[X,2X]$ in two prescribed reduced classes $r,s\bmod 8\ell$, conditioned on being distinct. The results below hold for any fixed $B$ and $\ell\le(\log X)^B$. For every fixed $A>0$ there is $C=C(A,B)$ such that summation up to $H=\lceil(\log X)^C\rceil$ has RMS complex error $O_{A,B}((\log X)^{-A})$ for each angle. The bound is uniform in both classes and in $a$. RMS here is over the family of inputs. By increasing $A$, summing the squared bounds also controls all the angles together. Each prefix takes polynomial bit time in $\log N$ using Jacobi symbols and precision $O_{A,B,C}(\log\log N)$ after the binary point with adequate guard bits. For a routine taking only $N,a,\ell$, use a common cutoff for each bit-length bin, for example $(\lceil\log_2 N\rceil)^C$ rounded up with integer $C$. There are at most three bins on the family, and the proof below bounds the sum of nonnegative squared errors in each bin by the corresponding unrestricted sum.

First truncate at $Y=X^{3/2}$. On a single progression modulo $\ell$, the partial sums of $\chi_N(m)$ are $O(\sqrt N\log N)$ by Pólya–Vinogradov. In fact $\chi_N(c+\ell k)=\chi_N(\ell)\chi_N(k+c\ell^{-1}\bmod N)$, and $\chi_N$ is primitive. Summation by parts bounds the omitted series by $O(\sqrt N\log N/Y)$ before the prefactor.

For a block $K<m\le2K$ (possibly cut short) fix coefficients $|b_m|\le1/K$, independent of the input within the family. In the rational-angle formula $c$, the parity, the phase, and $\chi_N(-\ell)$ are fixed by $N\bmod8\ell$ via quadratic reciprocity. Majorize the sum of squared moduli over the prime pairs by twice its sum over all odd $v\le4X^2$, with $\chi_v(m)=(m/v)$. Each $N$ has at most two representations in the family. Siegel–Walfisz gives family size $\asymp X^2/(\varphi(8\ell)^2\log^2 X)$. Expand the square. There are $O(K\log(2K))$ pairs $m,m'$ for which $mm'$ is a square, by writing $m=du^2,m'=dw^2$ with $d$ squarefree. Each inner sum over $v$ then costs at most $4X^2$. For nonsquare $mm'$ the symbol in the odd denominator is a nonprincipal character of modulus at most $4mm'$ on extending by zero to even integers. Pólya–Vinogradov bounds its interval sum by $K^{1+o(1)}$ (one may remove imprimitive Euler factors by a divisor sum). Thus
$$
 {\mathbb E}\left|\sum_{K<m\le2K} b_m\chi_N(m)\right|^2
 \ll \ell^2\log^2 X\left(\frac{\log(2K)}{K}+
                    \frac{K^{1+o(1)}}{X^2}\right).
$$
Apply the triangle inequality in RMS to dyadic blocks between $H$ and $Y$. The first term gives $O(\ell\log X\sqrt{\log(2H)/H})$ and the second $X^{-1/4+o(1)}$ up to powers of $\log X$. Restore the $O(\ell)$ prefactor and take $C$ sufficiently large. This proves the family guarantee. The earlier randomized interpolation gives a separate per-input guarantee. [Frolenkov on Pólya–Vinogradov](https://arxiv.org/abs/1107.0381) · [Koukoulopoulos on primes in progressions](https://doi.org/10.1112/S0010437X12000802) · [Earlier per-input algorithm](cyclotomic-fekete-probes.md)

## Matched product residues

Compare two families $(r,s)$ and $(r',s')$ satisfying $rs=r's'\bmod 8\ell$. For any fixed-degree polynomial in the $J_N(a/\ell)$ and their conjugates with coefficient absolute sum bounded by a fixed power of $\log X$, the family means differ by $O_A((\log X)^{-A})$ for every fixed $A$. The polynomial must be the same on the two families. It may depend on $X,\ell$ and the common product residue. The estimate allows $\ell\le(\log X)^B$.

Replace each reading by a common polylogarithmic prefix as above. The complete readings are $O(\log N)$ by interpolation, and the prefixes are $O(\ell\log(2H))$. A telescoping product and the RMS bound make the substitution error smaller than any chosen inverse power of $\log X$. Expanding a degree-$d$ prefix monomial gives terms proportional to $\chi_N(D)$, $D\le H^d$, with total coefficient absolute sum $O((\ell\log(2H))^d)$. For $X$ sufficiently large, every such $D$ is coprime to $N$. If its squarefree kernel divides $2\ell$, its symbol depends only on the common product class. Otherwise there is an odd prime dividing the kernel outside $2\ell$. Quadratic reciprocity and CRT show that the character of a prime argument has mean zero over reduced residue classes lifting either prescribed class modulo $8\ell$ to modulus $8\ell\operatorname{rad}(D)$. Siegel–Walfisz applies uniformly to these polylogarithmic moduli, giving errors $O_{H'}((\log X)^{-H'})$ for any fixed $H'$ (with constants depending on the fixed exponents). Independence before conditioning multiplies the two prime means. Excluding equal primes costs $O((\log X)^{O(1)}/X)$ on bounded symbols. Sum the errors with a sufficiently large $H'$. This proves the comparison.

**Mixed auxiliary orders.** The fixed-degree conclusion also holds when a polynomial uses *all* prime orders up to $(\log X)^B$ to distinguish the two example families modulo 56 below. The two families have the same product modulo 56. A degree-$d$ monomial involves at most $d$ orders $\ell_i$. Condition first on reduced classes of the two primes modulo $Q_0=\operatorname{lcm}(56,8\ell_1,\ldots,8\ell_d)$. This modulus is polylogarithmic for fixed $d$. The prefix error argument still applies uniformly: in the family size use $\varphi(Q_0)$ in place of $\varphi(8\ell)$, enlarging the cutoff exponent as needed. All phases, congruence indicators and optional weights depending only on $N\bmod Q_0$ are functions of the product class. Expand the prefixes, keeping these weights as functions of that class. Each resulting term is a bounded function of $N\bmod Q$, with $Q=\operatorname{lcm}(Q_0,8\operatorname{rad}(D))$ still polylogarithmic, times its scalar coefficient. On either original family the two primes individually are within arbitrary inverse log powers in total variation of uniform lifts of their classes modulo 56 to $Q$, by Siegel–Walfisz. Products of independent uniform lifts have the same distribution for both original families, since their product classes modulo 56 agree. Thus each term has matching means up to arbitrary inverse log powers times its bound. The sum of the sup bounds of the expanded terms in a monomial is $O(((\log X)^B\log(2H))^d)$ times its coefficient bound. Summing over monomials gives the result when the sum of their coefficient bounds is polynomial in $\log X$. This argument allows a growing list of different orders while controlling the number of readings multiplied together in any one term.

There is also a statement for general bounded Lipschitz functions of the entire vector at **fixed** $\ell$. For every common test bounded by 1 with Lipschitz constant at most 1 in Euclidean distance, the two expectations differ by
$$
 O_\ell\left(\sqrt{\frac{\log(2\log\log X)}{\log\log X}}\right).
$$
To see this, truncate first at $H=(\log X)^C$ for small RMS tail, then at $M=\lfloor\log\log X\rfloor$. In a dyadic block between $M$ and $H$, the same prime-progression estimate annihilates the terms with $\operatorname{sf}(mm')\nmid2\ell$ up to arbitrary log powers. The number of remaining pairs is $O_\ell(K\log(2K))$. Indeed for each squarefree $d\mid2\ell$ such a pair satisfies $dmm'$ square; write $dm$ and $m'$ as the same squarefree integer times squares and sum over that integer. The block RMS is $O_\ell(\sqrt{\log(2K)/K})$ plus an arbitrarily small log-power error. Summing gives the stated tail bound. Finally $Q=\operatorname{lcm}(8\ell,8\prod_{t\le M,\ t\ {\rm prime}}t)$ is at most a fixed power of $\log X$. The primes in each prescribed class are within $O_A((\log X)^{-A})$ total variation of uniform on its reduced lifts to $Q$, by Siegel–Walfisz summed over the lifts. The product of two independent uniform lifts is uniform on the lift of their product. All the symbols $(m/N)$ for $m\le M$ therefore have matching joint laws up to the same error. Combine with the two RMS tails and the Lipschitz bound. A fixed Lipschitz constant scales this estimate. Discontinuous tests, increasing sensitivity, and additional input-dependent features require separate analysis.

For a concrete distinction take $\ell=7$. The factor classes $(1,1)$ and $(9,25)\bmod56$ have the same product class $1$. At $a=1$ their true $|\Phi_N|$ values are exactly $1$ and
$$
 \frac{(2\sin(\pi/7))^2}{(2\sin(2\pi/7))(2\sin(4\pi/7))}
 =0.24697960\ldots .
$$
Thus no fixed-degree polynomial of the type above can uniformly approximate these cyclotomic magnitudes with absolute error $0.3$ on both families. The Lipschitz result gives the same obstruction for bounded fixed-Lipschitz readouts of all six complex Jacobi values. The mixed-order argument extends the polynomial obstruction to all polylogarithmically bounded orders. An arbitrary algorithm using the binary digits of $N$, or a nonlinear joint readout with growing degree or sensitivity, falls outside these estimates.

This particular distinction is also an existing cubic-field target in the repository. For $N=1\bmod7$ in these families, $f(T)=T^3+T^2-2T-1$ has nine roots modulo $N$ on the first family and none on the second. Its three roots in characteristic coprime to 7 are $z^i+z^{-i}$ for $1\le i\le3$ and $z$ a primitive seventh root. Frobenius at a prime $p$ fixes a root exactly when $p=\pm1\bmod7$. CRT gives the stated counts. The earlier Shanks experiments already produced conductor-7 splitting certificates on particular inputs and bounded the independent-seed strategy. This connection identifies the same local decision inside the small-root measurements. The previous certificate construction supplies no general decision procedure for it. [Earlier conductor-7 experiments](shanks-conductor-relations.md) · [Shanks on simplest cubic fields](https://doi.org/10.1090/S0025-5718-1974-0352049-8)

## Sources and finite checks

Mináč, Nguyen and Tân study cyclotomic divisors and arithmetic information in generalized Fekete polynomials. Klurman, Lamzouri and Munsch prove a limiting distribution for Fekete paths at prime conductors and varying angles. Granville and Soundararajan study the distribution of quadratic $L(1,\chi)$ over discriminants. The matched semiprime factors, fixed rational angles, public prefix and equidistribution statement above use a different family. I found no published evaluator converting these Jacobi readings into the required per-input cyclotomic comparisons. [Generalized Fekete polynomials](https://arxiv.org/abs/2206.11778) · [Fekete paths](https://arxiv.org/abs/2306.07156) · [Quadratic $L$-values](https://arxiv.org/abs/math/0206031)

The finite-period cotangent formula and independent dense coefficient enumeration agreed within $1.4\cdot10^{-13}$ for 54 complex readings. For all distinct pairs in the two example classes with primes from 900 through 1800, RMS errors against direct evaluation are below. Each pair contributes six roots, with the symmetric class counted once per unordered pair.

| Factor classes mod 56 | Pairs | Prefix 64 | Prefix 512 | Prefix 4096 |
| --- | ---: | ---: | ---: | ---: |
| $(1,1)$ | 3 | 0.38601 | 0.13312 | 0.03406 |
| $(9,25)$ | 12 | 0.15271 | 0.05916 | 0.01775 |

These small cohorts check the series and its truncation. The statements about the limiting families follow from the proofs. [Reproduction script](check_fekete_rational_points.py)
