# Subset counts at the decoder's first query and at the fixed index four

Write $H_n=\{h\bmod n:h^2=1\}$ for odd $n$, and define
\[
 F(n)=\sum_{h\in H_n}\sec^2(\pi h/n).
\]
This is the positive first theta coefficient at the **fixed** square index $4$, multiplied by $4n^2/\pi^2$. An input to $F$ consists solely of $n$. For positive Subset Sum we construct one squarefree $n$ together with all its prime factors, in randomized expected polynomial bit time. The number of solutions can be recovered by rounding a known multiple of $F(n)$. At a different modulus, the **first query actually issued** by the existing factoring decoder on that same $n$ also decides the instance, including the decoder's full allowed logarithmic error. These conclusions concern moduli with a growing number of prime divisors. [Decoder, coefficient definition and precision](positive-theta-factoring.md) · [Construction](first_moment_query.py)

## Prescribing the roots

Let the input weights have sum $S$ and target $0\le T\le S$. Append the marker $3S+1$, set $U=T+3S+1$, $L=4U$, and write $m$ for the number of marked weights. There are $c$ subsets of marked sum $U$, where $c$ is the original solution count. Put
\[
 R=2^{m+1},\quad E=1024 R\,2^J,\quad \epsilon=1/(EL),\quad
 \kappa=\epsilon/8,\quad \eta=\epsilon/(1024R)
\]
for an integer $J\ge0$. Take $m$ distinct odd primes $q_i>8192mR/\epsilon$ and $Q=\prod_iq_i$. For each marked weight $w_i$, take
\[
 b_i=\left\lceil q_i w_i(1-2\kappa)/L\right\rceil .
\]
These integers lie in $[1,q_i-1]$. Choose a prime $P$ with $P\equiv[b_i(Q/q_i)]^{-1}\bmod q_i$ for each $i$, and a power of two $H$ satisfying
\[
 H(1+4\epsilon)<n=PQ\le H(1+6\epsilon).
\]
The sampler below ensures $P>Q$ and $1/n<\eta/2$.

Hold the sign at $P$ negative. The CRT root obtained by flipping the local signs for the subset $I$ has normalized coordinate $-1/n+2\sum_{i\in I} b_i/q_i$ on the unit circle. This is within $\eta$ of $2t(1-2\kappa)/L$ for its integer subset sum $t$. Reflection gives the other sign at $P$. The unshifted coordinates range from zero to $2(4S+1)/L<2/3$. At $t=U$ they equal $1/2$ before the shift and $1/2-\kappa$ afterwards. Consequently exactly $c$ roots lie within $\eta$ of each of $1/2\pm\kappa$. All other roots are at circular distance at least $2/L-2\kappa-\eta$ from $1/2$. Distinct CRT sign vectors give distinct residues even when subsets have equal sums.

The older fixed-one interval construction programs these same idempotents. It lets the interval vary. Here the marker, small nonzero displacement and prescribed dyadic band align the clusters with two already specified measurements. Manders–Adleman's bounded quadratic feasibility uses a variable right-hand side. Jansen, Klein and Lassota give further restrictions on hard quadratic congruences. [Archive fixed-one intervals](../polylog_factoring_2026_11_27/fixed-one-window-hardness.md) · [Manders and Adleman](https://doi.org/10.1016/0022-0000(78)90044-2) · [Jansen, Klein and Lassota, Theorem 2](https://arxiv.org/pdf/2008.12928)

## Recovering the count and the coarse decision

For the fixed-index reading define $C_0=F(n)/(2\csc^2(\pi\kappa))$. For the decoder's first reading put $x=H/2$ and take **its own** auxiliary prime power $q\ge256n$, witness $A=q+nd\bmod nq$, and order $k=32(\operatorname{bitlength}(nq)+2)$. Then $\delta=d/q$ differs from $1/2-x/n$ by at most $2/q$, so $\epsilon<\delta<4\epsilon$. No root lies at $x$, by the cluster gaps and the same bounds for $1/2-x/n$. The initial scan through $|y|\le64$ finds only the trivial roots since $n>65^2$. As $H<n<2H$, $H/2$ is precisely the first seed in range.

Write $M=nq$, $S(M,A)=\sum_{r\in H_M}\sec^2(\pi Ar/M)$. Pairing the two padding signs gives $S(M,A)=2\sum_{h\in H_n}\sec^2(\pi(h/n+\delta))$. Define
\[
 C_1=\frac{S(M,A)}{2[\csc^2(\pi(\delta-\kappa))+\csc^2(\pi(\delta+\kappa))]}.
\]
Both $C_0$ and $C_1$ lie within $1/8$ of $c$. Indeed a cluster term has the form $\csc^2(\pi(s+e))$, $|e|\le\eta$, with $|s|=\kappa$ or $s=\delta\pm\kappa$. All nominal distances lie between $\epsilon/8$ and $5\epsilon$. Changing the sine causes a relative perturbation at most $\pi\eta/(2|s|)\le\pi/(256R)$. Inverting and squaring gives relative error below $1/(32R)$ for each cluster term. Each noncluster distance from the relevant pole exceeds $1/L$. Its inverse sine square is at most $L^2/4$. Dividing by the appropriate normalization, and using $|\sin\pi s|\le 5\pi\epsilon$, bounds the total noncluster contribution to either reading by $64R/E^2$. Thus $c=0$ gives $C_i\le64R/E^2$, whereas $c\ge1$ gives $C_i>7/8$. A reading within a two-sided multiplicative factor $2^J$ decides the instance by comparison with $2^{-J-1}$ after normalization. Relative precision $1/(32R)$ suffices to recover the full integer count. The sine factors can be enclosed in polynomial bit time, since their arguments are rational of polynomial bit length and their distance to a zero is bounded below explicitly.

For the actual high order let $v$ be the shortest absolute odd integer with $v^2=4A^2\bmod M$. It is $2M$ times the least distance of $h/n+\delta$ to a half-integer. Hence $v<11M\epsilon$ for YES and $v\ge2M/L$ for NO. The positive series satisfies $v^{-2k}\le T_k\le 8Rv^{-2k}$ by summing the two tails of each padded residue class of period $2M$. Set $s=\lfloor\log_2(M/L)\rfloor$. In the YES case $v<2^{s-1}$ and in the NO case $v\ge2^{s+1}$. Consequently even an integer within $\operatorname{bitlength}(M)$ of $\log_2 T_k$ is above $-2ks$ for YES and below it for NO. This test uses the high-moment query in the implementation unchanged. Exact counting above uses the first moment instead.

## Prime construction and size of the distortion

Generate two cores from disjoint dyadic prime intervals with lower endpoints $2^i\lceil8192mR/\epsilon\rceil$, $0\le i<2m$. Random integer sampling and primality tests have expected polynomial bit cost by the prime number theorem. Let the products be $Q_1,Q_2$ and $V=\max Q_i$. Try both CRT progressions for $P$ in the displayed band, sampling uniformly among progression members, with a fair random choice of core. The implementation uses FLINT primality proofs. AKS supplies the polynomial worst-case bit bound for each primality decision in the theoretical algorithm. The start exponent in the code ensures $P>V$, a nonempty candidate interval, and the stated size bounds. [Agrawal, Kayal and Saxena](https://annals.math.princeton.edu/2004/160-2/p12)

In fact it suffices to have $h=\log_2H$ of order $B=\log_2(4V/\epsilon)$. Here is the unconditional short-interval argument. For the product modulus $Q_1Q_2$, the classical exceptional-zero region allows at most one primitive real character with a real zero closer to one than $c/\log(3Q_1Q_2)$ for an absolute $c>0$. Any such character inducing a zero for both cores would have conductor dividing their gcd, which is one. Thus on one core every exceptional zero entering Thorner–Zaman's Theorem 1.1 satisfies $1-\beta\gg1/B$, or there is none. This uses the zero-free region for the *product* and does not assume that each core's individual region has the same width. In the theorem for that core take upper endpoint $X=H(1+6\epsilon)/Q_i$ and interval length $Y=2\epsilon H/Q_i$. For $h\ge C B$ with a sufficiently large absolute $C$, their main-term factor $\lambda$ is at least $1/2$ by (1.5), and $\lambda Y/\varphi(Q_i)\ge X^{9/10}$. This exceeds the required exponent in both exceptional and nonexceptional cases. In the exponent of the relative error, $\log Q_i=O(B)$, $\log(X/Y)=O(B)$, and $(\log X)^{2/5}(\log\log X)^{1/5}=o(\log X)$. The remaining denominator term $(\log(X/Y))^{2/3}(\log^+\!\log(X/Y))^{1/3}$ is also $O(B)$. Increasing $C$ makes the relative error less than $1/2$ for all sufficiently large inputs. The good progression therefore contains $\gg Y/(\varphi(Q_i)\log X)$ primes. Among its $O(Y/Q_i)$ candidates the success probability is $\Omega(1/h)$. The proof uses the short-interval prime theorem without a hypothesis on Dirichlet zeros. The archive's older two-core proof from Drappeau–Fiorilli also suffices with $h$ of order $B^3$. [Thorner and Zaman, Theorem 1.1, (1.5) and the zero-free region in §1.1](https://arxiv.org/pdf/2108.10878#page=1) · [Drappeau and Fiorilli, Lemma 2.2](https://arxiv.org/pdf/2003.02201#page=4)

The implementation doubles $h$ after $h^2$ independent failures. From the first sufficiently large stage the failure probability is $\exp(-\Omega(h))$, proving expected polynomial total bit cost. For a reduction requiring a fixed bit bound one may instead keep sampling at $h=\lceil C B\rceil$ for sufficiently large inputs, with the fixed constant just proved. Finite exceptional input lengths can be handled by direct enumeration. The resulting modulus has $b=O(m(J+m+\log L))$ bits, also after the decoder's one prime-power padding. For any fixed $0<\alpha<1$, take $J=(m+\operatorname{bitlength}(L)+12)^d$ with fixed $d$ satisfying $(d+1)\alpha<d$. Then $b^\alpha<J$ for all sufficiently large inputs. Even distortion $2^{b^\alpha}$ in either first-moment reading thus decides NP-complete Subset Sum in one query. A polynomial-time evaluator for every one of these inputs would put Subset Sum in randomized expected polynomial time. The count reduction starts from #SubsetSum and only needs a polynomial number of precision bits.

## Checks

The executable intercepted the first call of the unmodified decoder on 19 instances, enumerated 1,984 padded sign vectors in total, and checked both distorted decision endpoints using rigorous Arb enclosures. Independent subset enumeration agreed with rounding both first-moment readings on every instance. Counts included zero, six and ten. The largest padded modulus had 2,721 bits. The sign enumeration uses the supplied factors and measures verification only. Semiprimes have four roots when the factors are known, so this packing gives no hardness consequence at that promise. [Reproduce the 19 checks](check_first_moment_query.py) · [Fixed-index factoring reduction for few prime divisors](fixed-index-prime.md)
