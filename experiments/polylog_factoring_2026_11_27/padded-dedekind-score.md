# A Dedekind-sum score on the padding primes

## Design fixed before scoring

On $N=pq$, $N<\ell<2N$ prime, set $D=4\ell^{-1}\bmod N$ and $d=\min(D,N-D)$. Take the single public score $g=\operatorname{sgn}s(d,N)$, with a zero tie, where $s$ is the classical Dedekind sum. Use the complete Euclidean algorithm. The target is $R=Y_{\rm even}-d/N$ from the [padded-prime factoring criterion](padded-quarter-factor-periods.md#a-public-score-can-supply-the-signal). The sign convention matches folding because $s(-D,N)=-s(D,N)$. No threshold, alternative sign feature, or fitted parameter is needed.

The rationale is structural. $s(d,N)=\sum_x ((x/N))((dx/N))$ is a correlation of sawtooth functions, and the centered target is a sum of two sawtooth functions on the hidden prime grids. The repository already tested Dedekind signs against hidden residue and residuosity labels, and derived a factoring result for the local part of a Dedekind sum. Here the predictor sees the whole classical sum and is scored on the prime-padding residual at each modulus. Earlier padding experiments used two Euclidean quotients. Published distribution and restricted-average results concern other averaging measures. I found no theorem among the sources reviewed giving the required sign correlation on this prime slice. [Earlier Dedekind tests and local identity](../../notes/newfamily_results.md) · [Earlier padding features](padded-quarter-predictors.md) · [Girstmair on fixed denominators](https://www.impan.pl/shop/en/publication/transaction/download/product/81922) · [Minelli et al. on restricted averages](https://arxiv.org/abs/2301.00441)

Use 24 disjoint pairs of primes in each of $[1501,2101)$ and $[5501,6301)$, shuffled with seeds 28301 and 28302. For each pair, draw two independent samples with replacement of 32,768 eligible primes, uniformly from the full interval. Record the sample means $a_N,b_N$ of $gR$. The primary statistics per band are the mean of $(a_N+b_N)/2$ and the mean of $a_N b_N$. Conditional on $N$, the latter is unbiased for $\rho_N^2$, where $\rho_N=\mathbb E_\ell[gR]$. This accounts for the decoder accepting either correlation sign. Give descriptive 95% intervals over the 24 modulus-level statistics using $t_{23}$ standard errors. An effect to investigate further should have the same signed orientation in both bands with both intervals excluding zero, or have a positive squared-correlation interval in both bands. These are finite-screen criteria.

Check the exact public sign against the repository's integer reciprocity function. Check labels against explicit CRT roots on a subset of each sample and require the factor-supplied positive control $\mathbb E|R|$ to be positive at every modulus. The factors enter only in data construction, labels and validation. [Executable experiment](check_padded_dedekind_score.py)

## Results

The design was committed at `22e7cf9` before the first score run. There were 3,145,728 sampled prime queries over 48 moduli. The intervals below use moduli as the units of comparison. The two samples for each modulus have independent random draws with replacement, so the query count includes repeated primes.

| Factor band | Mean signed correlation [95% interval] | Mean squared correlation [95% interval] | Factor-supplied positive control |
| --- | --- | --- | --- |
| $[1501,2101)$ | $+0.0001474$ [$-0.0006931$, $+0.0009879$] | $+0.51\times10^{-6}$ [$-1.73$, $+2.75$] $\times10^{-6}$ | $0.333254$ |
| $[5501,6301)$ | $+0.0002257$ [$-0.0004387$, $+0.0008902$] | $-1.79\times10^{-6}$ [$-4.18$, $+0.60$] $\times10^{-6}$ | $0.333050$ |

Neither criterion was met. A negative estimate of the second moment is possible because it is the cross-product of independent noisy estimates. The observations leave smaller effects and other modulus distributions unresolved. The sign can be set aside unless a mechanism predicts a specific prime slice or a scaling law. The script prints every modulus and both estimates.

## The exact averaging identity already in the literature

A separate literature check found a precise reason the *unbounded* sum was worth considering. Dedekind's prime-index identity, generalized by Knopp, gives
$$
\frac1q\sum_{j=0}^{q-1}s(d+jp,pq)=
\left(1+\frac1q\right)s(d,p)-\frac1q s(qd,p).
$$
It averages over exactly the lifts with fixed residue modulo one hidden prime. The sum on the left uses the sawtooth definition also at the one nonunit lift for $p\nmid d$. It is a classical identity. [Kozuka, eq. (1.1)](https://www.jstage.jst.go.jp/article/kyushujm/58/1/58_1_1/_pdf) · [Dedekind sums and Hecke operators](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/abs/dedekind-sums-and-hecke-operators/B201667B44B5F7F290617017E88E4120)

Two consequences delimit its use. First, direct averaging indexes the lifts by $p$, which is unknown. Second, at $d=1$ the right side is at least $s(1,p)=(p-1)(p-2)/(12p)$. Indeed $s(q,p)\le s(1,p)$ by Cauchy–Schwarz on the two permuted sawtooth vectors. Consequently a public statistic bounded in magnitude by one could preserve all these fiber averages times a common scalar $c$ only if $|c|\le1/s(1,p)=O(1/p)$. Any unscaled statistic preserving them has mean square on the full grid at least $s(1,p)^2/p$ by Jensen's inequality on that one fiber. A uniformly bounded transformation that keeps a particular small target frequency while discarding large values would need a different argument. Taking the sign changes the fiber identity, which is precisely the bounded variant measured above.

Run from the repository root using NumPy, SymPy and gmpy2:

```sh
PYTHONPATH=. OPENBLAS_NUM_THREADS=1 python experiments/polylog_factoring_2026_11_27/check_padded_dedekind_score.py
```
