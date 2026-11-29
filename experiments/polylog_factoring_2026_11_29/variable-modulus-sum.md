# Searching weighted factor sums across many prime-square moduli

For $N=pq$ with distinct primes in $[X,2X]$, a search with input $N$ alone takes $N^{1/6+o(1)}$ expected bit operations and returns a certified factor on a fraction $1-O(1/\log X)$ of these inputs. The fraction here is over uniformly sampled primes. More precisely, the estimate holds for every fixed prime $q$ in the interval when $p$ ranges over the other primes. On the exceptional inputs the search can return inconclusive. The runtime expectation on each input is over the search's own random choices. These are separate statements. The result below is a research derivation and a prototype. Its scope is narrower than Harvey's deterministic all-input bound, and general subexponential factoring algorithms are asymptotically faster.

## Why vary the equation?

For a positive integer $t$, put $S=p+tq$. Then
$$
 S^2-4tN=(p-tq)^2.
$$
If an odd prime $\ell\nmid tN$ divides $p-tq$, then $S$ is one of just two possible residues modulo **$\ell^2$**. They are the roots of $4tN$ modulo $\ell^2$, computable from the input by a finite-field square root and a Hensel lift. Every modulus and every weight in the search is public. Small weights give us many chances to obtain this extra digit of precision. The orientation with $p,q$ interchanged works too.

For $p<q\le 2p$, both primes are at most $\sqrt{2N}$. The possible sums for each orientation lie in $[2\sqrt{tN},(1+t)\sqrt{2N}]$. For $t=1$ the upper bound sharpens to $3\sqrt{N/2}$. Take a band of odd primes $M\le\ell\le 2M$. Each root gives one run $S=S_0+\ell^2 k$, $0\le k<K$. For fixed $t$, there are $O(M)$ runs and their total length is
$$
W=O\big(M+(1+t)\sqrt N/M\big).
$$
An empty band or an unsuccessful search can return inconclusive. If a band prime divides $N$, we already have a factor.

## Sharing a table across different strides

For the distinct moduli with active runs put $H=\prod_\ell \ell^2$. Take a random unit $g\bmod N$, and write $r=g^H$, $g_\ell=g^{H/\ell^2}$. All the $g_\ell^{\ell^2}$ equal $r$. To construct the leaf bases without repeatedly computing large dense exponents, split the list in halves. Raise each parent's base by the squares in the sibling half before descending. This needs $O(J\log(2J))$ small modular powers for $J$ moduli. Computing $r$ costs another $J$ powers. Branches involving empty runs may be omitted.

At the prime corresponding to the first term in $S=p+tq$, we have $S\equiv1+tN\pmod{p-1}$. A true level therefore gives
$$
r^k\equiv g_\ell^{1+tN-S_0}\pmod p .
$$
Use a common list of $r^i$ for $0\le i<b$, with $b=\min(\max K,\lceil\sqrt W\rceil)$. Each run has giants at offsets $0,b,2b,\ldots$ formed with the multiplier $r^{-b}$. The [preceding collision algorithm](batched-lehman-levels.md) certifies distinct babies at both primes, checks full matches by solving the quadratic for $p$, and detects matches at one hidden prime by a product tree, a convolution and gcds. In the symmetric case $t=1$, $N+1-S=\varphi(N)$ gives a full-modulus match at every true level, so a sorted lookup alone suffices. With $t>1$, dropping the one-prime collision test would lose the guarantee.

For clarity about base selection, test $\gcd(r^i-1,N)$ for $1\le i<b$. A proper gcd splits the input. A full repeat yields a known order multiple $i$ for $r$; remove the two-part of $i$ and use its squaring chain, retrying only if this fails. Since $H$ is odd, passing from $g$ to $r$ preserves both local order valuations at 2. For a uniform unit these valuations differ with probability at least $1/2$, by independence and the cyclic-group valuation distribution. On that event either the babies certify or a factor is found. The expected number of trials is at most two. Random nonunits also immediately give factors. Tonelli–Shanks uses an independent random nonresidue search with bounded expected trials.

There are at most $O(J+\sqrt W)$ babies and giants in total: if the longest run is shorter than $\sqrt W$, there is just one giant per run. With sorting and fast polynomial arithmetic the bit cost, including prime enumeration, root finding, complement powers and all checks, is
$$
\widetilde O\left(M+\sqrt{(1+t)\sqrt N/M}\right)
$$
for $t$ polynomial in $\log N$. The polylogarithmic factors include bit arithmetic modulo $N$. Set $M=\lceil N^{1/6}\rceil$ and repeat for $1\le t\le (\lceil\log_2(N+1)\rceil)^3$. Even building a fresh tree for each $t$ costs $N^{1/6+o(1)}$ expected bit operations. This bound applies to unsuccessful runs as well.

## Why almost all prime pairs have a witness

Fix any prime $q\in[X,2X]$. Temporarily draw an **integer** $u$ uniformly in this interval. For every possible $N=uq$ the search band contains all primes in
$$
\mathcal L=[(4/3)X^{1/3},(5/3)X^{1/3}]
$$
for sufficiently large $X$. Put $T=\lceil(\log X)^3\rceil$, which is below the search's public weight cap. For each $\ell\in\mathcal L$, the classes $tq\bmod\ell$ for $1\le t\le T$ are distinct. Let $I_\ell$ indicate that $u$ belongs to any of these classes, let $Z=\sum I_\ell$, let $J$ be the number of primes in the band, and put $\mu=T\sum_{\ell\in\mathcal L}1/\ell$. The prime number theorem on a fixed-ratio interval gives $\mu\asymp T/\log X$.

A direct count of residues gives $\mathbb E I_\ell=T/\ell+O(T/X)$. For distinct primes $\ell,k$, the Chinese remainder theorem gives exactly $T^2$ qualifying classes modulo $\ell k$, so
$$
\mathbb E(I_\ell I_k)=T^2/(\ell k)+O(T^2/X).
$$
Expanding the square, using $I_\ell^2=I_\ell$, yields
$$
\mathbb E(Z-\mu)^2\le \mu+O\big((JT+J^2T^2)/X\big).
$$
Here $J=O(X^{1/3})$, so the error tends to zero. Thus the fraction of **integers** $u$ with $Z=0$ is $O(1/\mu)=O(1/(\log X)^2)$. The interval contains $\asymp X/\log X$ primes, hence the fraction among its primes is $O(1/\log X)$, uniformly in $q$. Excluding $u=q$ preserves this bound. Each remaining witness gives an actual split by the collision argument. No equidistribution of primes in individual progressions, GRH, or independence heuristic enters this proof. Increasing the fixed power of the weight cap from 3 to $A>2$ gives an exceptional prime fraction $O((\log X)^{2-A})$ by the same calculation.

This is a density statement for a specified distribution of inputs. It does not turn restarts on one exceptional semiprime into fresh draws from that distribution. A universal witness for this route would follow if every sufficiently large balanced pair had $\ell\mid p-tq$ in the stated band for some polylogarithmic $t$, in either orientation. The second moment leaves that question open; the solver can also split incidentally without a witness.

## Fourier and factorial comparisons

The indicator of the two lifted roots $\pm s\bmod\ell^2$ has complex Fourier coefficients $2\cos(2\pi js/\ell^2)$ in the unnormalized transform. Every coefficient is nonzero because the modulus is odd. For a product of distinct prime-square moduli, the Boolean union of these tests is one minus the product of their complement indicators. By the Chinese remainder theorem its Fourier transform has nonzero coefficients at every nontrivial frequency, and its mean is positive. An exact sparse Fourier representation of this particular mask is therefore unavailable. Structured evaluation is still possible: the collision algorithm actually uses convolution for its one-prime tests. The reorderable exponents do not evaluate a general $B!\bmod N$ any faster. Consecutive factorial blocks and fast multipoint evaluation are a separate technique. [Bostan, Gaudry and Schost](https://doi.org/10.1137/S0097539704443793)

Within this implementation the sieve alone enumerates $\asymp N^{1/6}/\log N$ primes. Any fixed positive power of $N$ grows faster than $L_N[1/3,c]$ for each fixed $c>0$. To reach that scale a change has to eliminate this enumeration as well as the cost of searching the remaining levels. The root stride $\ell^2$ comes from an exact square; when $v_\ell(p-tq)=1$, its valuation is exactly two. Merely performing a third Hensel step imposes an additional condition on the unknown factors.

## Prior work and benchmarks

- Harvey and Harvey–Hittmeir already use weighted factor sums, squared strides and collision searches. Hittmeir studies modular-hyperbola sieve sets and their sizes over prime powers. Our repository's existing bounded-degree lower bound explicitly limits the modulus families it treats. The point tested here is the combination of a different base for each prime-square stride with a common baby table, and the separate coverage argument using multiple weights. This search does not establish priority. [Harvey](https://arxiv.org/abs/2010.05450) · [Harvey–Hittmeir](https://arxiv.org/abs/2105.11105) · [Hittmeir](https://doi.org/10.1016/j.jnt.2023.02.010) · [Repository model and scope, §3.4](../../notes/cycloharvey_results.md)
- Umans and Wang obtain an all-input deterministic $1/6$ exponent *conditional* on their strong, efficiently decodable divisor-covering conjecture. Their sets encode divisibility of differences across two lists. Our average-input argument supplies no construction of their sets. [Umans–Wang, §5](https://arxiv.org/abs/2511.10851)
- The classic general number field sieve has heuristic constant $(64/9)^{1/3}\approx1.923$ at $L_N[1/3,c]$. Coppersmith's multiple-number-field variant gives about $1.902$ for a single general input. Targeting $c=1$ is more ambitious than either. [Buhler, Lenstra and Pomerance, §§11–12](https://www.cs.umd.edu/~gasarch/TOPICS/factoring/1993_Book_TheDevelopmentOfTheNumberField.pdf)
- As of 29 November 2026, recent preprints report stronger all-input bounds than Harvey's fixed power, including deterministic $O(\exp(3(\log N)^{3/4}))$, unconditional zero-error expected $L_N[1/3,105]$, and expected $L_N[1/3,2.97]$ under the Dirichlet GRH assumption in the last paper. These are the authors' results as stated; we have not audited their proofs. [Deterministic paper](https://github.com/google-research/google-research/tree/master/cogentic_research_papers/deterministic_factoring_l34) · [Unconditional randomized paper](https://github.com/google-research/google-research/tree/master/cogentic_research_papers/integer_factorization) · [Multilevel descent, Theorem 1.2](https://crypto.sjtu.edu.cn/factoring.pdf)

## Checks

Run `python check_variable_modulus_sum.py` with python-flint installed. The [implementation](variable_modulus_sum.py) exposes `balanced_search(N)` for the public band and weight cap, and narrower entry points for the controlled comparisons. The [checks](check_variable_modulus_sum.py) directly enumerate lifted roots, compare every complement base to a separately computed exponent, and verify the planned runs and returned factors on 630 unweighted and 396 weighted small pair/band tests. The tests also force a small-order retry and a modulus directly dividing the input.

On 512 seeded samples of distinct primes drawn uniformly from $[2^{19},2^{20}]$, using $M=\lceil N^{1/6}\rceil$, the weight cap changed the number of covered pairs as follows. Guaranteed coverage was measured from the known factors in both orientations. The solver received only $N$ and the public parameters.

| Weight cap | Pairs with a congruence witness | Pairs actually split |
|---:|---:|---:|
| 1 | 69 | 69 |
| 2 | 163 | 185 |
| 4 | 327 | 371 |
| 8 | 455 | 475 |
| 16 | 506 | 512 |

The extra splits come from genuine incidental gcds. This finite sample is a check on the solver and illustrates why the weights matter. The second moment establishes the asymptotic fraction.

For the planted 89-bit $N=464227515519012841877456627$, the unweighted search found $p=17592186044423$ with $\ell=36007$ while considering the public band $[27827,55654]$. It processed 2,607 primes, built 2,594 runs containing 4,428,582 levels, and found the square using 2,105 babies and 1,512 giants. On the separate 79-bit $N=377789535723607045084153$, weights 1 and 2 returned inconclusive. Weight 3 produced the factor $687195162223$ through a one-prime polynomial gcd, with 2,917 babies and 3,356 giants. The inputs were selected to exercise these code paths. Neither the examples nor the small cohort measure a speedup against optimized factoring software.

The [NFS follow-up](nfs-prime-square.md) tests the prime-square condition as a rule for choosing an algebraic polynomial on each rational-smooth row.
