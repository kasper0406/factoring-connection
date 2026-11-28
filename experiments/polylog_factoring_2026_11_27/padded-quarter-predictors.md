# Public predictors for the padded quarter parity

For a balanced semiprime $N=pq$, each auxiliary prime $N<\ell<2N$ defines $k=\ell^{-1}\bmod N$. The raw bit is the parity of the number of roots $1<x\le\lfloor N\ell/4\rfloor$ of $x^2=1\bmod N\ell$. We compared public predictors on the same complete set of eligible primes for each held-out $N$. [Padded-quarter reduction](fixed-quarter-prime-padding.md) · [Reproduce the experiment](check_padded_quarter_predictors.py)

## What the public triangle predicts

Write $g_N(a)=\operatorname{sgn}\cos(2\pi a/N)$ and $B(k)=1-4\|2k/N\|$. The corrected oracle sign is $H(k)=g_N((u+1)k)g_N((u-1)k)$ for either mixed root $u$ modulo $N$. Apart from the global roots $\pm1$, the two lifts over the public roots constitute one opposite pair. A representative is $1+\ell[-2k]_N$. Its normalized distance from $[-2k]_N/N$ is $1/(N\ell)$. Since the odd grid is at least $1/(4N)$ away from a quarter endpoint, the public pair contributes precisely when $g_N(2k)=+1$. Also $g_N(2k)=\operatorname{sgn}B(k)$. For the raw parity $r$ this gives

$$(-1)^r=-\operatorname{sgn}(B(k))H(k).$$

Thus predicting $\operatorname{sgn} B$ for $H$ is exactly the constant prediction $r=1$. Any gain or loss against this baseline is identical for the raw and corrected tasks. The checker verifies both identities against all eight CRT roots on three eligible primes of every modulus.

## Frozen model and sampling design

The initial band contains the 78 primes in $[521,1042)$. Shuffle once with Python seed `20261128`, pair consecutive primes, fit on the first 18 semiprimes and test on the final 21. All moduli have disjoint prime factors. Use every prime $\ell\in(N,2N)$ for each $N$. Since these intervals can overlap between moduli, split each auxiliary prime by the low bit of its fixed SplitMix64 hash. Each test prediction uses training observations from the opposite auxiliary-prime fold. Every test $(N,\ell)$ therefore has both a new modulus and a prime identity absent from the table that predicts it. Only the scorer and the training labels have access to true factors. The public predictor takes $N$, $\ell$, and the fitted table.

The baseline sign uses the exact triangle. For the primary alternative, group the triangle into eight equal bins and use a table indexed also by the following public features.

* The Jacobi symbol $(k/N)$, computed by reciprocity. Algorithms for Jacobi symbols have polynomial bit cost without a factorization. [Brent–Zimmermann](https://arxiv.org/abs/1004.2091)
* The residues of $N,\ell$ modulo 8 and of $k$ modulo 4.
* The first two Euclidean quotients for $N,k$, each capped at four. On the terminal single-step case the second entry is set to one.
* A fixed estimate of relative factor size. Use the largest odd integer $a\le\sqrt{2N/3}$ and the nearest coprime odd integer $b$ among the three odd candidates nearest $N/a$, breaking ties downward. The surrogate feature is the corrected sign at $k$ from a mixed root with signs $+1\bmod a,-1\bmod b$ modulo $ab$. Use a neutral category if no candidate is coprime or if $ab=N$. The estimate stays fixed throughout testing.

For each training cell sum $H-B$ and divide by its count plus eight, weighting each modulus to supply 1,000 effective observations per auxiliary fold. At prediction use the sign of $B$ plus this fitted residual. The four secondary tables each use the triangle bin and one feature family. All features, bins, shrinkage and model comparisons were fixed before scoring. The replication band was added after seeing the initial results to check the Euclidean-quotient observation with the same fitted tables. It uses the first 42 primes in an independent shuffle of $[1049,2081)$ with seed `20261129`, again forming 21 disjoint pairs.

Each modulus receives equal weight. The paired accuracy difference uses candidate and baseline on exactly the same primes. The conditional residual is $\mathbb E_{\ell\mid N}[f(k)(H(k)-B(k))]$, where $f$ is the predicted sign. The reduction's unconditioned residual multiplies this by $(\pi(2N)-\pi(N))/N$. Intervals use the 21 modulus-level values and the Student $t_{20}$ multiplier, as descriptive estimates of between-modulus variation. Each within-modulus accuracy is exhaustive. Intervals for the four secondary comparisons are unadjusted for multiplicity.

## Held-out accuracy and replication

The initial band contained 957,489 eligible $(N,\ell)$ pairs. On the raw bit, always predicting odd achieved **74.8930%** mean accuracy. The joint table reached **74.8759%**, improving on 9 moduli, matching on 1 and losing on 11. The larger band contained 3,348,311 eligible pairs. Always predicting odd reached **74.9505%** there, and the unchanged joint table reached **74.9237%**, winning on 4 of 21 moduli. The table gives paired gains in percentage points, with 95% modulus-level intervals.

| Features beyond triangle bin | Initial gain [interval] | Larger-band gain [interval] |
|---|---:|---:|
| All four families (primary) | −0.0171 [−0.0381, +0.0040] | −0.0268 [−0.0391, −0.0146] |
| Jacobi | −0.0037 [−0.0187, +0.0112] | −0.0018 [−0.0097, +0.0060] |
| Congruences | −0.0080 [−0.0384, +0.0225] | −0.0271 [−0.0435, −0.0107] |
| Euclidean quotients | +0.0155 [+0.0012, +0.0298] | −0.0055 [−0.0126, +0.0016] |
| Surrogate factor geometry | +0.0059 [−0.0136, +0.0253] | −0.0042 [−0.0098, +0.0013] |

The Euclidean-quotient table won on 14 initial moduli, tied on 1, and lost on 6. In the larger band it won on 6, tied on 2 and lost on 13. The initial advantage did not replicate. The joint table's paired change ranged from −0.1079 to +0.0555 percentage points per modulus in the first band, and from −0.0764 to +0.0198 in the larger band. Mean conditional residuals for baseline and joint were respectively −0.002112 and −0.002018 initially, and −0.000991 and −0.001076 in the larger band. The script prints every modulus's paired change and joint residual.

These sampled moduli are small enough for the reduction's preliminary trial division to split them. They test the predictor on the specified oracle bits at finite sizes. An asymptotic residual guarantee or a restriction on other uses of these data would require a separate argument.
