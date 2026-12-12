# Adaptive masks with one queried bit per pair

**12 December 2026. Proposed unconditional bound.** The [progression argument](README.md) allows a different candidate list on each long arithmetic progression. Here we permit dispersed bits with no long contiguous run of hidden bits. This costs a smaller constant in the exponent. The proof uses an averaged Fourier bound over odd moduli and a separate argument for small squarefree parts.

## Statement

Let $L=\sqrt{\log X\log\log X}$, $\mathcal L=e^L$, and fix $0<\beta\le1$. In each aligned block of $4^n=X^{\beta+o(1)}$ integers write the input as its block start plus $n$ base-four digits. Reveal the block start and allow querying one bit in each digit. The order and choice of high or low bit in any digit may depend on previous answers. Any unqueried digit can be refined by exposing one bit. Other than these answers, coefficient generation is fixed before seeing the unknown bits.

On each resulting leaf choose at most $\mathcal L^c$ rows $A_i-k_iN$ with integer coefficients, $|A_i|\le X^C$, $1\le k_i\le X^C$, and distinct $A_i/k_i$, with $c,C>0$ fixed. For inputs $N=O(X)$ in the block, the fraction with a zero row or with some row lacking a prime of odd valuation absent from all other rows is at most

$$
\mathcal L^{c-\beta/(12c)+o(1)}.
$$

In fact the estimate holds on each full leaf separately. The bound excludes every square dependency outside this fraction, even allowing arbitrary subset selection afterwards. It makes no claim about unrestricted adaptive generation.

For the square-root buckets $b=\lfloor\sqrt N\rfloor$ of the [baseline](../../relation-bounds.tex), take the largest $4^n\le\sqrt X/Y$, where $Y=\exp(\log X/\sqrt{\log\log X})$. Aligned blocks crossing bucket or dyadic boundaries cost $O(X/Y)$ input exceptions. On every remaining block $b$ is constant. Thus $\beta=1/2$ and **$c<1/\sqrt{24}$** suffices to exclude dependencies on all but $o(X/\log^2 X)$ inputs, including a vanishing fraction of any cohort of size $\gg X/\log^2 X$ as exceptions. This covers alternating bit queries on almost the entire lower half of $N$. The constant is a sufficient bound, with no sharpness claim.

## Leaf structure and odd moduli

Each transcript specifies fixed queried bits. Changing any other bits leaves the whole transcript unchanged by induction. Hence on a uniform leaf $N=N_0+Z$ with

$$
Z=\sum_{j=0}^{n-1} c_j4^j\epsilon_j,\qquad c_j\in\{1,2\},
$$

where the $\epsilon_j$ are independent uniform bits. Put $H=2^n$ and $f(s)=\mathbb E e^{2\pi i sZ}$. For odd $q>1$ let $F(q)=\sum_{1\le a<q,\ (a,q)=1}|f(a/q)|$ and put $F(1)=1$.

**Averaged bound.** For dyadic $Q\ge2$ with $Q^6\le4^n$,

$$
\sum_{Q\le q<2Q,\ q\ {\rm odd}} F(q)\ll Q^{1-\kappa},
\qquad \kappa=\tfrac14\log_2(4/3)>0.
$$

Group the low $3b$ digits into three consecutive blocks of $b=\log_2 Q$ digits. Each unshifted block has support inside $[0,Q^2)$ and $Q$ distinct equiprobable values. For its characteristic function $g$, orthogonality gives $\int_0^1 |g|^2=1/Q$. For the fourth moment, the integral is the probability that two independent pair sums agree. At each free-bit position the signed difference of four bits takes values $-2,-1,0,1,2$ with probabilities $(1,4,6,4,1)/16$. Condition successively from low to high on the existing carry. Divisibility through the next free-bit position requires one residue of this signed difference modulo $2^{\rm gap}$. Its probability is at most $1/2$ for a unit gap and $3/8$ for gaps at least two. At the final bit the difference must cancel the carry exactly, also costing at most $3/8$. Unit gaps cannot be adjacent since the free positions are $2j$ or $2j+1$. Thus

$$
\int_0^1 |g|^4\le 2^{-b}(3/4)^{\lfloor b/2\rfloor}\ll Q^{-1-2\kappa}.
$$

For any trigonometric polynomial $P$ of frequencies in $[0,2Q^2]$, summing $|P|^2$ over these reduced fractions costs $O(Q^2\int_0^1|P|^2)$. Indeed the fractions have circular separation at least $1/(4Q^2)$. Bound each value by its average on a disjoint arc of that length plus the integral of $|(|P|^2)'|$ there. Cauchy–Schwarz and Parseval bound the total derivative integral by $2\|P\|_2\|P'\|_2\le8\pi Q^2\|P\|_2^2$. Apply this to $P=g$ and $P=g^2$. Shifting a block by powers of four permutes the reduced numerators at each odd modulus. Drop unused factors of modulus at most one in $f$ and apply Hölder with exponents $2,4,4$ to the three blocks. The bound is $O(Q^{1/2}Q^{(1-2\kappa)/2})$ as claimed.

## Counting the failures

Fix a row on a leaf. Write it as $g(B-hZ)$ with $g=\gcd(A_i-k_iN_0,k_i)>0$ and $\gcd(B,h)=1$. A zero costs one input. Let $S$ contain the primes dividing $2g\prod_{j\ne i}|A_i k_j-A_j k_i|$, so $|S|\ll_C \mathcal L^c\log X$. On a failing nonzero row the determinant argument in the [progression proof](README.md#proof) forces

$$
B-hZ=\sigma d a^2,\qquad \sigma=\pm1,\quad a\ge1,\quad
d>0\ \text{squarefree supported on } S .
$$

Write $R=4^{n/6}$. There are three cases.

**Small kernel $d\le 2R$.** Count points on the leaf grouped by $(d,\sigma)$. Each pair of different points in one group has a positive difference $\Delta$ in their $Z$ coordinates satisfying

$$
h\Delta=d|a-a'|(a+a').
$$

There are at most $3^n$ differences by the digit description. For each, the number of ordered triples of factors of $h\Delta$ is $X^{o(1)}$ by the divisor bound. Each triple and sign determine at most one unordered pair since $a,a'$ are positive and the row is injective. This counts all $d$ together. For $J$ points in these groups, Cauchy–Schwarz yields $J^2\ll R(J+3^nX^{o(1)})$. Thus $J\ll R+\sqrt{R3^n}X^{o(1)}=H X^{-\Omega_\beta(1)}$, using $4^{1/6}\cdot3<4$.

**A prime $p>Y$ in $d$.** Either the congruence is impossible or $Z$ is fixed modulo $p$. Hold all but the lowest $\lfloor\log_4 Y\rfloor$ digits fixed. Their remaining contribution has range less than $p$, so at most one assignment works. The fraction here is $O(|S|/\sqrt Y)$, smaller than every fixed negative power of $\mathcal L$.

**Remaining $d>2R$.** Delete any factor 2 and multiply successive primes until the product $D$ first exceeds $R/Y$. Then $D$ is odd, $R/Y<D\le R$ and $D\mid B-hZ$. Primitivity forces $(D,h)=1$. Fourier inversion, grouping frequencies by reduced denominator, bounds the probability of any one residue class modulo $D$ by $D^{-1}\sum_{q\mid D}F(q)$. Put $\alpha=(\log\log X)/(2cL)$. Sum over the allowed $D$ and overcount by dropping restrictions on $D/q$ except squarefreeness and support. This gives

$$
(R/Y)^{-\alpha}\prod_{p\in S}(1+p^{\alpha-1})
\sum_{\substack{q\le R\\ q\ {\rm odd}}} q^{\alpha-1}F(q).
$$

The last sum is $O(1)$ by the dyadic bound since eventually $\alpha<\kappa/2$. The product is $\exp(o(L))$ by the same Chebyshev estimate as in the [progression proof](README.md#split-by-the-squarefree-kernel). Finally $\alpha\log(R/Y)=(\beta/(12c)+o(1))L$. Summing over rows gives the stated result.

## Check and next obstruction

Run `python3 check_masks.py` with assertions enabled. [Recorded checks](mask-checks.txt) exhaust all mask orientations through seven digits, compare direct counts against 903 reduced-denominator expansions, and check all 15 nonempty subsets for each of 4,096 inputs assigned adaptively to 64 leaves. Fourier reconstruction uses floating-point arithmetic only as a numerical check. The energy, valuation, subset and difference checks use integers. These finite checks test identities and implications, not the limiting threshold.

The proof needs three disjoint blocks of scale $Q^2$ and a saving from the bounded frequency of unit gaps. With the present splitting, $R$ is limited by the three blocks before the difference count becomes binding. The [higher-moment extension](bounded-gaps.md) treats one hidden bit per **three** input bits and then any fixed digit width, with weaker constants. Also, arbitrary computed predicates need not yield a digit cube at all. The broader [priced valuation model](https://github.com/kasper0406/factoring-connection/blob/026856012f35175b6a5730ac8e74b467272e25d3/notes/lowerbound_results.md) still requires its own hypotheses.
