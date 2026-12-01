# Splitting from the coefficient at square index four

Let $F(m)=\sum_{h^2=1\bmod m}\sec^2(\pi h/m)$ for odd $m>1$. Suppose a classical routine accepts just $m$ and returns a positive rational number in $[F(m)/D,DF(m)]$ in polynomial bit time. Let $n$ be odd, with at least two distinct prime divisors, and suppose $|H_n|=2^{\omega(n)}\le R$. There is a verified randomized splitting algorithm with expected bit cost polynomial in $R,D,\log n$ and the reading cost. Every reading has the form $F(n\ell)$ with $n<\ell<2n$ prime. The procedure supplies no variable index or square witness. For semiprimes $R=4$. The bound also applies to products of prime powers with $\omega(n)=O(\log\log n)$ when a polynomial upper bound on $R$ is used. Verification by gcd permits recursion. Conversely, supplied factors and the bound on $R$ give a direct polynomial-time approximation by CRT enumeration and elementary trigonometric evaluation, for example to any specified polynomial number of relative precision bits. [Original varying-witness reduction](positive-theta-factoring.md) · [Algorithm](fixed_index_prime.py)

## What one padding prime measures

Use $B(t)=\sec^2(\pi t)$, $a=\ell^{-1}\bmod n$ and $e=1/(n\ell)$. Choose the padding sign positive. The normalized CRT root whose sign vector at $n$ is $h$ equals $(h-1)a/n+e\bmod1$, since multiplying this expression by $n\ell$ gives $1+(h-1)a\ell$. Pairing opposite sign vectors gives
\[
 F(n\ell)=2\sum_{h\in H_n} B((h-1)a/n+e).
\]
The two entirely public phases correspond to $h=1,-1$. Every other frequency $h-1$ has a proper gcd with $n$. For a chosen $a\in\mathbb Z/n$ the only possible sampling prime is $\ell=n+[a^{-1}]_n$ where the representative is in $[0,n)$. Primality can therefore be tested before requesting a coefficient.

Put $m=4R$. Define $G(a)=0$ for nonunits, for composite padding candidates, or when $\|2a/n\|>1/8$ (distance to the nearest integer). On the remaining inputs set $G(a)=1$ if the returned value exceeds $16DRm^2$. Assume $n$ sufficiently large relative to $m$, as ensured by the trial-division alternative below. The two public summands on this gate are bounded by $2$ each. Wherever $G=1$, some hidden summand exceeds $8m^2$. As $|\sin\pi u|\ge2\|u\|$, its unshifted phase $(h-1)a/n$ has distance at most $1/(4m)$ from a half-integer (the displacement $e$ is at most $1/n^2$).

The normalized Fejér kernel $K_m(t)=|m^{-1}\sum_{j=0}^{m-1} e^{2\pi ijt}|^2$ has constant term $1/m$ and absolute Fourier coefficient sum one. For $\|t\|\le1/(4m)$, $K_m(t)\ge 8/\pi^2$, by the sine formula and concavity on $[0,\pi/4]$. The trigonometric polynomial
\[
 W(a)=\sum_{h\in H_n\setminus\{1,-1\}}
    [K_m((h-1)a/n-1/2)-1/m]
\]
therefore exceeds $1/4$ everywhere on the support of $G$. Its coefficient absolute sum is at most $R$ and its frequencies have the form $j(h-1)$ for $0<|j|<m$. When the least prime factor exceeds $m$, every such frequency has a proper gcd with $n$, including after reducing modulo $n$. Thus some divisor-bearing Fourier coefficient of $G$ has magnitude at least $\mathbb E_a G/(4R)$. This uses correlation with a polynomial having no constant term. It allows every admissible oracle answer, with no smoothness assumption on its errors.

## Enough actual primes pass the test

Choose any mixed root $u$ for the proof and let $v=(u-1)a/n$, $w=(-u-1)a/n\bmod1$. Take the rectangle
\[
 \|v-1/2\|\le 1/(256DmR),\qquad \|w-1/2\|\le1/16 .
\]
Its sum of coordinates is $-2a/n\bmod1$, so it satisfies the public gate. For sufficiently large $n$ relative to $DmR$, $v+e$ has distance at most $1/(128DmR)$ from a half-integer. Its contribution alone exceeds $16D^2 Rm^2$ (including the factor two). Every prime in the rectangle is accepted even at the minimum admissible reading.

Here are details for unbalanced factors and prime powers. Write $b=\operatorname{bitlength}(n)$ and $P_0$ for the least prime divisor. In a nonzero Fourier mode $(j,k)$ with $|j|,|k|\le K<P_0$, the numerator $j(u-1)+k(-u-1)$ is $-2k$ at the prime powers where $u=1$, and $-2j$ at the others. Its reduced conductor $r$ therefore lies between $P_0$ and $n$. Averaged over primes $n<\ell<2n$, the mode is an inverse-prime exponential sum modulo $r$ with primitive numerator. The medium and large modulus estimates of Fouvry and Shparlinski give, uniformly,
\[
 |\mathbb E_\ell e_r(t\bar\ell)|\ll P_0^{-0.49} b^3+n^{-c} b^3
\]
for some absolute $c>0$ and $(t,r)=1$. For each prefix endpoint $X=n,2n$ use their medium bound $\tau(r)^{1/2}r^{-1/2}X\log^2(2X)+\tau(r)r^{1/4}X^{4/5}\log^{3/2}(2X)$ up to $r=X^{3/4}$ and their large bound $(X^{15/16}+r^{1/4}X^{2/3})r^{1/1000}$ above it. In the former use $\tau(r)\ll r^{1/1000}$, and in both divide by the dyadic prime count $\asymp n/\log n$. Their §3.1 permits prime prefixes. No ratio condition on the prime factors of $n$ enters. [Fouvry and Shparlinski, §§3.1–3.3, Theorems 3 and 4](https://www.imo.universite-paris-saclay.fr/~etienne.fouvry/Fou-Shpar-Ternary-form.pdf#page=10)

The two-dimensional Erdős–Turán–Koksma inequality bounds rectangle discrepancy by a constant times $1/K+(P_0^{-0.49}+n^{-c})b^3\log^2(2K)$. The rectangle's area is $1/(1024DmR)$. Take $K$ a sufficiently large constant times $DmR$ and suppose $P_0>(C DRb)^{C_0}$ for sufficiently large absolute constants. Then the error is less than half that area (also $n\ge P_0$). Among actual padding primes the accepted fraction is $\gg1/(DmR)$, hence among all residues $\mathbb E G\gg1/(bDmR)$. The largest guaranteed factor-bearing Fourier magnitude is $\gg1/(bDR^3)$. The archive used these prime sums to calibrate predictions for a product of two quarter signs on balanced semiprimes. Here the acceptance set, trigonometric polynomial, and output frequency differ. [Earlier prime-cohort analysis](../polylog_factoring_2026_11_27/padded-quarter-prime-calibration.md)

If $P_0$ falls below that polynomial cutoff, trial division suffices. The algorithm can interleave doubled trial bounds and successively halved Fourier thresholds, without knowing the constants in the prime estimates. At threshold $\tau$, standard chosen-evaluation Fourier list recovery costs $\operatorname{poly}(b,1/\tau)$ and includes each frequency of magnitude at least $\tau$ with arbitrarily prescribed constant success probability. The archive implements it by sampling interval energies and capping each level of the search tree. Its stage cost is $O(\tau^{-6}\operatorname{poly}(b))$ oracle and bit operations up to bit-polynomial working precision and oracle cost: $O(\tau^{-4}\operatorname{poly}(b))$ paired samples, $O(\tau^{-2}b)$ energy calculations. Gcd verifies every output. Once the proved threshold is reached, fresh samples make the per-stage failure probability below $2^{-20}$, sufficient for the expected total bit bound despite geometric stage growth. For small $P_0$, even all the Fourier stages preceding the successful trial division cost polynomial time in $DRb$. This split uses just one fixed scalar function of a single integer. [Akavia, Goldwasser and Safra](https://people.csail.mit.edu/akavia/2003-focsAGS.pdf) · [Archive cyclic list recovery](../polylog_factoring_2026_11_27/quarter_fourier_recovery.py)

## How close a native estimate gets on two prime powers

For two distinct odd prime-power components the allowed error distribution matters. Consider errors measured on uniform padding **primes** for each fixed $n$. If the multiplicative promise fails on at most $c_0/D$ of the primes for sufficiently small absolute $c_0$, the proof still recovers a divisor. Indeed $R=4$, the good rectangle has prime density $\gg1/D$, $|W|\le R$, and changing one bit there costs at most $R$ in the unnormalized correlation. The prime cohort itself has density $\asymp1/b$ in the chosen-input domain, which appears on both sides of the comparison. The same large-least-prime condition or trial division applies.

There is a fully explicit polynomial-time rational forecast almost attaining that scale. For each of the two public phases $z=e,-2a/n+e$ put $B_0(z)=\max(1,1/(16\|z-1/2\|^2))$. Then $B/4\le B_0\le B$. Return
\[
 \widehat F=2D[B_0(e)+B_0(-2a/n+e)] .
\]
It always respects the upper distortion bound. For $D\ge4$, a failure of the lower bound forces at least one of the two hidden phases to be within $O(1/D)$ of a half-integer, since the public contribution is at most $4\widehat F/D$. The same discrepancy estimate bounds the prime fraction in these strips by $O(1/D)$. Conversely, on the good rectangle the public contribution is bounded and the hidden summand exceeds the threshold above. This forecast fails there, on $\Omega(1/D)$ of the primes. Thus its actual failure rate is $\Theta(1/D)$ under the large-least-prime condition. A polynomial-time forecast with $o(1/D)$ failures uniformly (for growing polylogarithmic $D$) would cross the proved recovery threshold. The exponent already attained by this public formula alone is insufficient evidence for such a gain. This focuses the native problem on detecting some of the large hidden contributions, beyond approximating the usual value.

## Verification

Across three factorizations, seven distortion/fixture combinations checked the Fourier signal on complete dyadic prime cohorts. At $701\cdot709$ there were 36,757 padding primes. With $D=4$ and all readings at their lower endpoints, 53 primes passed; a divisor-bearing frequency had magnitude at least $0.0001014$ (rounded). The native forecast failed on 18.636% of that prime cohort. The other inputs had three distinct primes and a repeated prime, respectively. Direct CRT sums at sampled primes checked the measurement formula. The code tested the kernel bound at both extremal supports and computed dense Fourier transforms for the small fixtures. The experiment uses factors to generate the readings. The proof of the randomized running time uses sampled list recovery. [Reproduce the prime-cohort experiments](check_fixed_index_prime.py) · [Fixed-index hardness when the number of prime divisors grows](prescribed-first-query.md)
