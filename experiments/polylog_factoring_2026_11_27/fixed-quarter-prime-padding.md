# Fixed, unscaled quarter parity on three-prime inputs suffices to split a semiprime

Suppose an oracle accepts an odd squarefree integer $M$ with exactly three prime factors. It returns the parity of the number of integers $1<x\le\lfloor M/4\rfloor$ satisfying $x^2=1\bmod M$. Then a randomized algorithm splits every product $N=pq$ of two distinct odd primes in polynomial time in $\log N$ and the cost of an oracle call. The right-hand side and the quarter window are fixed throughout. The largest oracle modulus is less than $2N^2$. If the oracle includes $x=1$, flip its bit before use.

The earlier scaled-quarter reduction already has a precedent in Goldwasser, Micali and Tong. It receives a variable square on one modulus. Here adjoining one prime to the modulus gives a product of two shifted signs. The proof below extracts a factor from that product. An implementation of the unscaled oracle on unfactored inputs remains open. [Scaled-quarter reduction and its precedent](quarter-fourier.md) · [Goldwasser–Micali–Tong](https://fog.misty.com/perry/Bleichenbacher/Goldwasser-1982-FOCS.pdf)

## The bit returned by the padded modulus

Put $g(t)=\operatorname{sgn}(\cos 2\pi t)$ and $g_N(x)=g(x/N)$. An opposite pair $\pm x$ of nonzero roots has a representative in the first quarter exactly when $g_N(x)=+1$. Choose the hidden root $u=1\bmod p$, $u=-1\bmod q$ for the proof. Reversing its sign gives the same formulas. For unit $k\bmod N$, let $\ell=N+[k^{-1}]_N$ using the least nonnegative representative. Query $M=N\ell$ only if $\ell$ is prime. Produce zero on all other inputs, including nonunits. The eligibility indicator $A(k)$ has mean

$$\mu=\frac{\pi(2N)-\pi(N)}N\sim\frac1{\log N}.$$

Indeed each prime strictly between $N$ and $2N$ is coprime to $N$ and corresponds to one unit $k$. Testing each candidate for primality takes polynomial bit time. [Prime number theorem](https://dlmf.nist.gov/27.12) · [Agrawal–Kayal–Saxena](https://doi.org/10.4007/annals.2004.160.781)

For a root $z\bmod N$ and $\delta=\pm1\bmod\ell$, the CRT lift is $x=\delta+\ell[(z-\delta)k]_N\bmod M$. Remove by public parity addition the first-quarter contributions from the four lifts over $z=\pm1$ that were counted by the oracle. The four remaining roots form two opposite pairs, represented by $z=u$ and $\delta=\pm1$. For these pairs, $x/M$ differs on the circle from $[(u-\delta)k]_N/N$ by $1/M$ in magnitude. The odd $N$ grid stays at least $1/(4N)$ away from a quarter boundary, and $\ell>4$. The correction therefore preserves the sign. Each of the two pairs contributes one if its sign is positive. Raising $-1$ to their combined parity gives the product of the signs. Thus using at most one call per $k$ gives

$$ F(k)=A(k) H(k),\qquad H(k)=g_N((u+1)k)g_N((u-1)k). $$

## Remove the public Fourier terms

Let $B(k)=1-4\|2k/N\|$, where $\|\cdot\|$ denotes distance to the nearest integer. This is $\int_0^1 g(t+2k/N)g(t)\,dt$ because the signs differ on a fraction $2\|2k/N\|$ of a period. Write $\langle f,h\rangle=N^{-1}\sum_k f(k)\overline{h(k)}$. Pointwise $F(H-B)=A(1-HB)\ge A(1-|B|)$. At most $\epsilon N+4$ grid points have $1-|B|<\epsilon$ for $0<\epsilon<1$. Indeed $2k$ permutes the grid, and these points lie within $\epsilon/4$ of either 0 or $1/2$ on the circle. Taking $\epsilon=\mu/2$ proves

$$\langle F,H-B\rangle\ \ge\ \mu^2/4-2\mu/N.$$

This uses only the number of primes in the interval. No distribution theorem about their modular inverses or their dependence on $u$ is required.

Take $K=(\operatorname{bitlength}(N))^4$ and first trial-divide through $2K$. For the remaining cases let $P$ be the degree-$K$ Fejér mean of $g$. It is bounded by one, has variation at most four, and has coefficients $O(1/(1+|r|))$. Translating $g$ by $t$ costs at most $4\|t\|$ in $L^1$. Integrating against the Fejér kernel, bounded by $O(\min(K,1/(K\|t\|^2)))$, gives $L^1$ error $O(\log(2K)/K)$. On a uniform grid of order $Q$ the mean error increases by at most $8/Q$, by comparing each cell integral with its endpoint value using the variation of $|g-P|$. The two arguments $(u\pm1)k/N$ separately traverse grids of orders $p$ and $q$ as $k$ ranges over all residues. Hence replacing $H$ by the product of the two copies of $P$ costs $O(\log(2K)/K+1/\min(p,q))$ in its correlation with the bounded $F$. [Fejér kernel, §6.2](https://courses.mai.liu.se/GU/TATA66/Dokument/kompendium.pdf)

In that product the terms with indices $r+s=0$ sum to $B_K(k)=\int_0^1P(t+2k/N)P(t)\,dt$. Uniformly $|B-B_K|\le2\|g-P\|_1$. Both replacements together cost $o(\mu^2)$. Thus the remaining terms have correlation $\gg\mu^2$ for sufficiently large $N$. Their sum of absolute coefficient weights is $O(\log^2(2K))$, by the coefficient bound. Some $r+s\ne0$, $|r|,|s|\le K$, consequently gives

$$ f=(r+s)u+r-s\bmod N,\qquad |\widehat F(f)|\gg \frac1{(\log N)^2(\log\log N)^2}.$$

The triangle inequality applies to the labeled expansion of the correlation even when frequencies coincide. For any such label $f=2r\bmod p$ and $f=-2s\bmod q$. Since $q>2K$ is odd and $0<|r+s|\le2K$, $\gcd(f-2r,N)=p$ exactly. This argument also explains why subtracting the public terms matters.

The sampled Fourier list decoder finds every frequency above the stated threshold with bounded failure probability using polynomially many evaluations of $F$ and polynomially many bit operations. Try $\gcd(f-2r,N)$ for every returned frequency and $|r|\le K$, verify a proper divisor, and retry on failure. An explicit asymptotically smaller threshold such as $(1+\operatorname{bitlength}(N))^{-4}$ suffices for large inputs. The finite initial range can be handled by trial division. The squarefree-three-prime promise supplies exactly the padded queries used by this reduction. [Sampled Fourier decoder and cost](quarter-fourier.md) · [Akavia–Goldwasser–Safra](https://people.csail.mit.edu/akavia/2003-focsAGS.pdf)

## A fixed fraction of the prime queries may be wrong

Fix any constant $\eta<1/32$. For each $N=pq$, let the reported bit be wrong on at most a fraction $\eta$ of the primes $\ell\in(N,2N)$. Those primes can be chosen adversarially for that $N$. The same reduction still splits $N$ in randomized polynomial time. This also holds for randomized reports with mean error at most $\eta$ over a uniform eligible prime and fresh private randomness on each call.

Write $W(k)=1-|B(k)|$. We first show that the mean of $W$ over eligible $k$ is asymptotically at least $1/8$, uniformly as $N$ grows. For any $0\le t\le1$, the set $S_t=\{k:W(k)<t\}$ consists of a bounded number of cyclic intervals and has at most $tN+O(1)$ points. We need to bound how many primes can have inverse in those intervals.

Fix $0<\beta<1/4$ and put $z=N^\beta$. For squarefree $d\le z^2$ coprime to $N$, count all pairs with $k\in S_t$ and $N<\ell<2N$, $k\ell\equiv1\bmod N$, $d\mid\ell$, initially allowing composite $\ell$. Writing $\ell=dv$ gives $kv\equiv d^{-1}\bmod N$ on rectangles of total side lengths $|S_t|$ in $k$ and $N/d+O(1)$ in $v$. Rubinstein's rectangle estimate gives

$$ A_d=X/d+O(N^{1/2+o(1)}),\qquad X=|S_t|\varphi(N)/N. $$

The error is uniform in the endpoints and the unit target $d^{-1}$. Rounding the $v$ interval affects the main term by $O(1)$. [Rubinstein, Theorem 4.3](https://arxiv.org/pdf/math/0610612#page=11)

Apply Selberg's upper-bound sieve with the primes up to $z$ coprime to $N$. The unsieved count is $|S_t\cap(\mathbb Z/N)^\times|=X+O(1)$ by inclusion-exclusion over the two prime divisors, so it can replace $X$ throughout the sieve estimate. All primes in $(N,2N)$ survive. The bound is $X/G_N(z)$ plus a remainder at most $\sum_{d\le z^2}3^{\omega(d)}O(N^{1/2+o(1)})=N^{1/2+2\beta+o(1)}=o(N/\log N)$, where $G_N(z)=\sum_{d\le z,\,(d,N)=1}\mu_{\rm Mob}(d)^2/\varphi(d)$ and $\mu_{\rm Mob}$ is the Möbius function. Grouping $\sum_{j\le z}1/j$ by the product of distinct primes of $j$ gives $G_1(z)\ge\log z$. Removing the primes of $N$ costs at most $\prod_{p\mid N}(1+1/(p-1))=N/\varphi(N)$ since each squarefree $d$ splits into a divisor of $N$ and a coprime part. Thus $X/G_N(z)\le |S_t|/\log z$. [Selberg upper bound with remainder, equation (1)](https://people.math.harvard.edu/~elkies/M229.18/sieve.pdf)

Divide by $\pi(2N)-\pi(N)\sim N/\log N$. This gives $\Pr[W<t\mid A=1]\le t/\beta+o(1)$ uniformly in $t$. Integrating the complementary bound from $0$ to $\beta$ yields $\mathbb E[W\mid A=1]\ge\beta/2-o(1)$. Taking the lower limit as $N$ grows and then letting $\beta$ approach $1/4$ gives $1/8$.

For the corrected reported sign $\widetilde F$, flipping one eligible answer changes $F(H-B)$ by at most four. Therefore $\langle\widetilde F,H-B\rangle\ge\mu(1/8-4\eta-o(1))$. The same inequality holds in expectation for randomized signs. For each fixed $\eta<1/32$ the positive margin survives the Fejér approximation above and yields a recoverable frequency. Finite small inputs can be handled by trial division. The guarantee is per semiprime over its own auxiliary primes. Aggregate accuracy across unrelated moduli does not imply it.

## Finite checks

The checker scanned every integer in the padded first quarter for all 70 eligible primes across $N=15,21,35,77,221$. The corrected signs agreed at every queried scale. Three larger inputs used exact enumeration of the eight CRT roots as the oracle control. On the unbalanced input $17\cdot193$, the prime mask retained 385 scales, the residual correlation was $0.07765$, and the frequency $2314$ had magnitude $0.04586$ and gave divisor 17. At $101\cdot109$ the corresponding figures were 1,130 scales, $0.06958$, and magnitude $0.04280$ at frequency 5557, giving divisor 101. The finite checks use dense FFT energies to exercise the decoder. The theorem uses sampled energies. [Reproduce](check_fixed_quarter_prime_padding.py)

On $101\cdot109$, predicting the corrected sign using only the sign of the public triangle $B$ got 832 of the 1,130 answers right. Starting from the true answers, reversing the 35 answers most damaging to the residual still left correlation $0.05847$. The first measurement evaluates an actual public predictor. The second tests the decoder's tolerance using labeled controls.

Small quadratic characters also miss the bit on the promised family. For $N=17\cdot19$ and $\ell=353,593$ the Jacobi symbols of $2,3,5,7$ at $N\ell$ agree, as do all the pairwise Legendre symbols of the three primes. The full first-quarter root sets are respectively $\{1,15180,26827\}$ and $\{1,39730\}$. These symbols together give the same observation for two opposite answers. [Reproduce the counterexample](check_fixed_quarter_prime_padding.py)
