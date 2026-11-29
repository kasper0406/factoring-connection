# What the divisors of the neighbors tell us

For a specified candidate $d$, divisibility is periodic: $d\mid n+k$ exactly when $n\equiv-k\pmod d$. If $d\mid n+k$ then $\gcd(d,n)=\gcd(d,k)$. In particular every divisor of $n+1$ is coprime to $n$. If a near-hit algorithm supplies candidate **products**, a gcd can remove these false positives simultaneously. For example the true hit 29 and the near hit 30 at $n=899$ give $\gcd(899,29\cdot30)=29$. A product containing both hidden primes can give the whole modulus, in which case subdivide the product tree. For a count or Fourier reading the false hits' identities need to be recovered or their weighted contribution evaluated. The archive related relaxed windows to divisors of neighboring integers and bounded uniform Fourier detectors at the precision required for rounding. [Window identity](../../notes/topblock_results.md) · [Fourier detector and scope](../../notes/analytic_results.md)

There is a cheap analytic description of the average contribution. There is also a quantitative limitation for predictions from divisibility data alone. Fix $I=(X,2X]\cap\mathbb Z$, $L=\mathrm{lcm}(1,\ldots,2X)$ and write $A(n)=\sum_{d\in I}\mathbf1_{d\mid n}$. Throughout the probability statements below, $n$ is uniform modulo $L$. This is a full-period model, distinct from sampling semiprimes near $X^2$ or giving an algorithm the integer $n$ itself.

## Direct precedents and what the available bounds exclude

Sica's *Factoring with Hints* (first posted in 2009 and published in 2021) proves that full factorizations of $O(N^{1/3+\varepsilon})$ integers surrounding a semiprime $N=pq$ suffice for deterministic recovery in $O(N^{1/3+\varepsilon})$ bit operations, for each fixed $\varepsilon>0$. Theorem 1 takes the hints as input. The analytic computation produces a weighted sum across a block. Subtracting the known neighbors isolates an approximation to $\sigma_{1/2}(N)=1+\sqrt p+\sqrt q+\sqrt N$. This is a sufficient number of hints. The minimum number required remains open under the contemplated running-time restriction. The archive previously catalogued Sica in its prior-art map and in the floor-sum work. Li's 2026 preprint also uses actual neighboring divisor counts to correct a smoothed evaluation of the divisor summatory function in Lemma 6; the output there is a cumulative count. [Sica, Theorem 1 and §7](https://doi.org/10.1515/jmc-2020-0078) · [Repository prior-art map, §38](../../notes/prior_art_map.md) · [Earlier floor-sum analysis](../../notes/floorsum_results.md) · [Li, Lemma 6](https://arxiv.org/pdf/2609.29949#page=8)

The batch-product step has a separate history. The Pollard–Strassen approach tests blocks using fast polynomial evaluation and gcds, with subsequent refinements by Bostan–Gaudry–Schost and Costa–Harvey. Theorem 5.2 of Umans–Wang gives sufficient hypotheses for a general sequence covering all small divisors: efficient interval products modulo the current cofactor and efficient factorization of individual entries allow recursive extraction. Constructing a suitable sequence within the desired bit budget is part of the problem. [Bostan, Gaudry and Schost](https://specfun.inria.fr/bostan/publications/BoGaSc07.pdf) · [Costa and Harvey](https://arxiv.org/abs/1201.2116) · [Umans and Wang, Theorem 5.2](https://users.cms.caltech.edu/~umans/papers/UW2025.pdf#page=17)

There is an elementary obstruction for one particular product:
\[
 \gcd\!\left(N,\prod_{j=1}^{K}(N-j)(N+j)\right)=\gcd\!\left(N,(K!)^2\right).
\]
Reduction of each pair modulo $N$ proves the identity. If $K$ is smaller than every prime divisor of $N$, every factor drawn solely from these nonzero shifts is a unit modulo $N$. In contrast, consider the product of the distinct $d$ in $[2,\lfloor\sqrt N\rfloor]$ for which $d\mid N+j$ for some $|j|\le K$, **including the central shift**. For $N=pq$, $K<p<q$, exactly one nonunit occurs, namely $p$. A single gcd of this product with $N$ gives $p$. The algorithmic question is whether this second product or a substitute with the same gcd can be evaluated modulo $N$ cheaply from $N$ alone. The neighbor-profile and Fourier lower bounds below concern their specified models and leave this construction open.

## One neighbor

Give the predictor $m=\gcd(n+1,L)$, equivalently the complete divisibility profile of $n+1$ at every modulus through $2X$. Its optimal squared-error estimate is exactly
\[
 \mathbb E[A(n)\mid m]=\sum_{X<d\le2X,\ (d,m)=1}\frac1{\varphi(d)}.
\]
For $p^a\mid d$, if $p\mid m$ the hit is impossible. Otherwise the local coordinate of $n$ avoids $-1\bmod p$ and is uniform on its remaining residues. The probability of $p^a\mid n$ is $1/\varphi(p^a)$. Different prime coordinates are independent, also conditionally on the full profile. The exponent of a prime present in $m$ supplies no further change to the formula. There is a simple negative covariance for the two raw counts. The joint probability for $d\mid n,e\mid n+1$ is $1/(de)$ when $(d,e)=1$ and zero otherwise. Thus $\operatorname{Cov}(A(n),A(n+1))=-\sum_{d,e\in I,(d,e)>1}1/(de)$.

For a numerical example in the factoring regime use $I=(15,30]$. Both $253+1=2\cdot127$ and $481+1=2\cdot241$ have just 1 and 2 as divisors through 30. Yet $253=11\cdot23$ has one factor in the band and $481=13\cdot37$ has none. The observation is the same even though the target counts differ.

Given the actual neighboring integer $u=n+1$, a fast main term for the conditional average is
\[
 (\log 2)\,\frac{\zeta(2)\zeta(3)}{\zeta(6)}
 \prod_{p\mid u}\frac{(p-1)^2}{p^2-p+1}
 +O\!\left(\frac{(1+2^{\omega(u)})\log(2X)}{X}\right).
\]
Indeed $d/\varphi(d)=\sum_{h\mid d}\mu^2(h)/\varphi(h)$. The harmonic sum of $j$ coprime to $u$ on $(Y,2Y]$ is $(\varphi(u)/u)\log2+O(2^{\omega(u)}/Y)$, by inclusion-exclusion, also for $Y<1$. Summing this at $Y=X/h$ yields the error above: $\sum_{h\le x}1/\varphi(h)\ll\log(2x)$ follows by the same divisor expansion and convergence of $\prod_p(1+1/[p(p-1)])$. Partial summation bounds its weighted tail. The same Euler product yields the displayed zeta constant. This is the classical reciprocal-totient average with a coprimality restriction. [Sums of reciprocals of multiplicative functions](https://www.math.okayama-u.ac.jp/mjou/mjou1-46/mjou_pdf/mjou_21/mjou_21_155.pdf)

Testing only primes $p\le Y$ for divisibility of $u$ changes the main term by $O(\log(2u)/(Y\log Y))$, because each omitted factor differs from one by $O(1/p)$. Thus if $u\asymp X^2$, any fixed inverse-polynomial-in-$\log X$ accuracy for the **conditional mean** is attainable in polynomial bit time. The finite-band remainder is $X^{-1+o(1)}$ uniformly there by the elementary factorial bound on $\omega(u)$. The zeta factors at fixed integers can be approximated at this accuracy even by truncating their defining series at a polynomial in $\log X$.

## All the divisibility data on the surrounding shifts

Reveal $\gcd(n+k,L)$ for every $0<|k|\le K$, and let $B=\mathbb E[A\mid\text{these data}]$. Nonlinear algorithms using all these profiles jointly have squared error at least $\operatorname{Var}(A)-\operatorname{Var}(B)$. We derive exact finite formulas and, when $K\to\infty$ with $\log K=o(\log X)$,
\[
 \frac{\operatorname{Var}(B)}{\operatorname{Var}(A)}
 \sim e^\gamma\frac{\log K}{\log X}.
\]
The same leading term holds with just the positive shifts $1,\ldots,K$. For fixed $K$ the numerator is bounded as $X\to\infty$. The conclusion is about squared error on a complete period. Existence of a factor in a band is a different loss, and one input can of course be easy to factor.

Write $w_h=\sum_{d\in I:h\mid d}1/d$. The exact expressions are
\[
 \operatorname{Var}(A)=\sum_{h=2}^{2X}\varphi(h) w_h^2,\qquad
 \operatorname{Var}(B)=\sum_{h=2}^{2X}(g*\mu)(h) w_h^2.
\]
For each prime $p$, let $e=\lfloor\log_p K\rfloor$ and $t=\min(p-1,2\lfloor K/p^e\rfloor)$; for one-sided shifts omit the two. Define the multiplicative function $g$ by $g(1)=1$ and
\[
 g(p^a)=p^a\quad(1\le a\le e),\qquad
 g(p^a)=p^{e+1}/(p-t)\quad(a>e).
\]
To verify the formula put $U_a=\mathbf1_{p^a\mid n}$ and $B_a=\mathbb E[U_a\mid\text{local profiles}]$. For $1\le a\le b$ we have $\mathbb E[B_a B_b]=\mathbb E[B_a U_b]$. On $U_b=1$, the event $U_a$ is recognized with certainty if $a\le e$ by using the shift $p^a$. Otherwise the zero residue mod $p^e$ is known. The shifts divisible by $p^e$ test exactly $t$ nonzero next digits. If $p^b\mid n$, none hits, and the next digit has $p-t$ possibilities including zero; subsequent digits are unconstrained. Hence $B_a=p^{e+1-a}/(p-t)$ there. These computations give $\mathbb E[B_aB_b]=p^{-a-b}g(p^a)$. CRT independence now gives the divisor-pair contribution $g((d,f))/(df)$ to $\mathbb E B^2$. Expanding $g((d,f))$ by divisor convolution proves the second variance identity after subtracting $w_1^2$. For the first use $\mathbb P(d\mid n,f\mid n)=(d,f)/(df)$.

Put $c=(\log2)^2/\zeta(2)$. Uniformly through $2X$ one has $w_h=(\log2)/h+O(1/X)$ and $w_h\ll1/h$. Summing $\varphi(h)/h^2$ by the Möbius formula proves $\operatorname{Var}(A)=c\log X+O(1)$. For the second identity the coefficients $a(h)=(g*\mu)(h)$ are nonnegative. At $p^j$ they are successive differences of $g$, equal to $\varphi(p^j)$ through $j=e$, at most $\varphi(p^{e+1})$ at the next index, and zero afterwards. For $p>4K$ the only jump is $O(K/p)$ at $j=1$. Consequently
\[
 Z_K=\sum_{h\ge1}a(h)/h^2\sim\prod_{p\le K}(1+1/p)
 \sim e^\gamma\log K/\zeta(2).
\]
For details the full local totient sum is $1+1/p$. For $p\le K$ the omitted local tail is at most $p^{-e-1}$, whose sum tends to zero by domination by $p^{-2}$. For $K<p\le4K$ use $\sum 1/p=o(1)$ there, and above $4K$ use $\sum  O(K/p^3)=o(1)$. Mertens' product theorem gives the last equivalent. Under the weights $a(h)/(h^2Z_K)$, the mean of $\log h$ is $O(\log(2K))$: sum $O(\log p/p)$ through $4K$ and $O(K\log p/p^3)$ thereafter. Markov's inequality makes the weight above $\sqrt X$ negligible when $\log K=o(\log X)$. On the remaining range $h w_h=\log2+O(X^{-1/2})$. This proves the claimed ratio. For bounded $K$ simply use convergence of $Z_K$.

## Paying for near hits separately in a Fourier filter

Here is a precise tradeoff for the earlier bandwidth question. Allow a uniform filter $f$ on $\mathbb Z/d$ to ignore all residues within $K$ of zero because their nonzero contributions will be subtracted exactly. Require $f(0)=1$ and $|f(r)|\le\epsilon$ elsewhere. If $s$ distinct Fourier residues are used and $2K+1\le d$, then
\[
 s(2K+1)\ \ge\ d[1-(d-2K-1)\epsilon^2].
\]
Indeed $\|f\|_2^2\ge1$ using unnormalized sums, and its energy outside the exceptional cells is at most $(d-2K-1)\epsilon^2$. For any one cell Cauchy–Schwarz on the Fourier support bounds its squared amplitude by $(s/d)\|f\|_2^2$. Sum over the $2K+1$ cells and rearrange. This is the elementary concentration argument underlying finite Fourier uncertainty bounds. When $d\asymp\sqrt n$ and a termwise worst-case precision permits rounding a sum over $\asymp d$ candidates, correcting polylogarithmically many shifts still leaves $\Omega(d/(2K+1))$ Fourier residues. The inequality counts frequencies in the representation. A geometric-series closed form can evaluate many modes simultaneously at a single candidate. [Donoho and Stark](https://epubs.siam.org/doi/10.1137/0149053) · [Archive uncorrected detector](../../notes/analytic_results.md)

There is also a construction within a logarithmic factor of this bandwidth. For all $d\le D$ use $H=\lceil D/(K+1)\rceil$ and $f(\theta)=|H^{-1}\sum_{j=0}^{H-1}e^{2\pi i j\theta}|^{2r}$. At any uncorrected grid point, $\|\theta\|\ge(K+1)/D$ and the normalized geometric sum is at most $1/(2H\|\theta\|)\le1/2$. Thus $r=\lceil\log_4(1/\epsilon)\rceil$ suffices, using at most $2r(H-1)+1$ frequencies. An exact aggregate correction involves the weights $f(k/d)$ of actual divisors $d\mid n-k$ in the band. Their conditional mean derived above addresses a statistical question; it cannot be substituted as an exact correction by the variance theorem alone.

## Scope and verification

At $X=100{,}000$, the exact moment identities evaluated numerically give 4.52% of variance captured by the entire profile of $n+1$, and 22.92% by the ten profiles at offsets $\pm1,\ldots,\pm5$. The program checked the moment identities against direct grouping and exact rational conditional means on 186,840 full-period input/parameter combinations. Another 408 exact prime-power checks covered one- and two-sided offsets, including multiple tested digits. The comparison with the fast Euler product used four neighboring inputs at one band. [Code](neighbor_divisors.py) · [Reproduce](check_neighbor_divisors.py)

Ford studies the distribution of integers having a divisor in an interval. Erdős–Pomerance–Sárközy study repeated values of arithmetic functions on shifted integers. The statistic here conditions a dyadic count on the entire bounded divisibility profiles of specified neighbors. The archive already identified which nearby integers create the extra hits. This calculation gives the optimal mean-square prediction from those profiles and a fast estimate of its one-neighbor value. It leaves algorithms that use additional arithmetic of the known input, products of identified candidates, or joint evaluations of a different Fourier statistic outside the bound. [Ford](https://annals.math.princeton.edu/2008/168-2/p01) · [Erdős, Pomerance and Sárközy](https://math.dartmouth.edu/~carlp/PDF/49.pdf)
