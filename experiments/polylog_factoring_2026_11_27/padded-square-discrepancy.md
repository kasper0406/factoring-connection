# Can a local square test detect excess even labels?

Let $N=pq$ be a balanced semiprime, $\ell$ a prime in $(N,2N)$, $k=\ell^{-1}\bmod N$, and $d=\min([4k]_N,N-[4k]_N)$. Write $Y=1$ if the number of roots $1<x\le N\ell/4$ of $x^2=1\bmod N\ell$ is even. The public forecast is $d/N$. The exact criterion says that $Y=1$ precisely when $d^2-mN$ is an integer square for **some** positive odd $m\le d^2/N$. We tested local square plausibility at a single specified $m(N,d)$ against the paired residual $Y-d/N$. [Exact square criterion](padded-quarter-odd-multiples.md) · [Calibrated even-label forecast](fixed-quarter-prime-padding.md) · [Reproduce with Python, NumPy and SymPy](check_padded_square_discrepancy.py)

## Tests fixed before examining either cohort

Choose the largest positive odd $m\le\lfloor d^2/N\rfloor$ for which the least residue of $T=d^2-mN$ modulo 16 lies in $\{0,1,4,9\}$. The subsequent tests use the full integer $T$. At most eight odd candidates are needed, since their residues modulo 16 repeat and $N$ is odd. This chooses the smallest nonnegative $T$ in this search and permits both possible parities of its square root as $d$ varies.

The common gate requires $8d\ge N$ and an admissible $m$. Exclude exact integer squares of $T$ from both local tests and report them as a separate positive control. Such a square certifies an even label and already gives a divisor by the square criterion. On the remaining gate, define the following weights; each weight is zero outside it.

| Test | Public weight | Quantity being tested |
|---|---|---|
| Primary | Legendre symbol $(T/\ell)$ | Whether quadratic residuosity at the padding prime predicts even-label excess |
| Secondary | Jacobi symbol $(T/L)$, with $L$ the smallest odd integer at least $\sqrt N$ | Whether a modulus near the factor scale gives a comparable signal |

A zero symbol has zero weight. The sign orientation was fixed positive for local square plausibility. This is related to Heath-Brown's use of quadratic characters to detect squares. Here a true even label may have a square witness at an entirely different multiplier. The square sieve does not imply a nonzero correlation for the chosen $m$. [Heath-Brown, *The square sieve and consecutive square-free numbers*](https://doi.org/10.1007/BF01475576)

## Sampling and uncertainty

There is no training or threshold selection. In each of the prime bands $[2203,3001)$ and $[4001,5401)$, shuffle all primes with Python seeds `20261130` and `20261201`, respectively. Pair the first 48 in shuffle order to obtain 24 distinct semiprimes per band with disjoint factors. These bands exclude all factor primes used in the earlier held-out predictor experiment. For each $N$, use NumPy PCG64 with seed equal to the band seed plus $N$ to draw 131,072 auxiliary primes without replacement, uniformly from all primes strictly between $N$ and $2N$. Each candidate and the forecast see exactly the same sampled $(N,\ell)$ pairs. Both bands and both candidates were specified before scoring. [Earlier feature families](padded-quarter-predictors.md)

For each modulus compute $s_N=\operatorname{mean}_{\ell} w(N,\ell)(Y-d/N)$, including zero weights in the denominator. A positive value gives more residual in the positive-symbol direction. Subtracting the forecast per observation allows the two signs to select different distributions of distances. This statistic directly measures signed excess over the forecast. Each modulus receives equal weight. The reported intervals are the mean of the 24 scores plus or minus $t_{23,0.975}$ times their standard error. They describe variation across sampled moduli and include within-modulus sampling noise. The program prints every modulus's scores. Its scoring labels use the factors, with three independent checks against the eight raw CRT roots per modulus. Feature computation uses only $N$ and $\ell$.

## Results

The primary score changed from negative to positive in replication. The 95% modulus-level intervals include zero in both cohorts. The secondary score showed the same change in sign. Across 6,291,456 paired queries, neither character gave a reproducible signed excess once exact squares were removed.

| Weight | Initial mean [95% interval] | Replication mean [95% interval] | Moduli with positive excess, initial / replication |
|---|---:|---:|---:|
| $(T/\ell)$ on the common gate | −0.000199 [−0.000531, +0.000133] | +0.000208 [−0.000345, +0.000761] | 7/24, 14/24 |
| $(T/L)$ on the common gate | −0.000049 [−0.000403, +0.000306] | +0.000074 [−0.000390, +0.000537] | 10/24, 11/24 |
| Exact-square indicator | +0.000555 [+0.000522, +0.000588] | +0.000307 [+0.000290, +0.000323] | 24/24, 24/24 |

The local gate retained 74.93% and 74.98% of all sampled queries. The initial even rate was 0.250178 against a 0.250053 mean forecast. The replication even rate was 0.250258 against 0.250140. The denominator $L$ was coprime to $N$ on all 48 moduli. The positive control found 2,548 exact square witnesses initially and 1,391 in the larger band, all with even labels. These modulus sizes remain small enough for the factoring reduction's trial-division preprocessing.

## Why the exact-square control becomes rare

The eight odd candidates span offsets $0,2,\ldots,14$ from the largest admissible odd integer before the mod-16 test. The initial remainder is less than $2N$. Thus at every selected candidate $0\le T<16N$. On an exact hit $r^2=T$, we have $r<4\sqrt N$ and $r<d$. The folded roots of $r^2=d^2\bmod N$ are exactly $d$ and $|4uk|_N$, for the hidden mixed root $u$. Hence $r=|4uk|_N$. Multiplication by $4u$ permutes the residues, so each folded value has at most two preimages $k$. Each eligible prime gives a distinct $k$. There are at most $8\sqrt N+O(1)$ eligible exact hits at any $N$, out of $(1+o(1))N/\log N$ auxiliary primes. The indicator's mean excess is therefore at most $O(\log N/\sqrt N)$. Other multiplier schedules and joint tests on many square candidates have different hypotheses.

More generally, inspecting **every** admissible odd $m$ within $\Delta$ of $d^2/N$ can certify at most $2\sqrt{\Delta N}+O(1)$ eligible primes across the entire input $N$. Every genuine witness then has $r\le\sqrt{\Delta N}$, and the same folded-root count applies independent of the number of multiplier tests. In particular a search restricted to a polylogarithmic distance from this endpoint still has exponentially small coverage in the input bit length.

## Quadratic phases of the square residue

We also tested the publicly computable sine and cosine of $2\pi a d^2/N$. For each $N$, let $P$ be the number of primes in $(N,2N)$ and define the complex score

$$
C(a)=\frac{1}{P}\sum_{N<\ell<2N,\ \ell\ \mathrm{prime}}(Y-d/N)\exp(-2\pi i a d^2/N).
$$

The magnitude covers any phase shift at this frequency. For each unit square $x\bmod N$ there are two folded roots $d$. For a given $d$, the two possible scales are $k$ and $-k$. Their two candidate padding integers sum to $3N$, which is odd, so at most one can be prime. Each bin $x$ therefore receives at most two queries. If $B_x$ denotes the sum of their residuals, Parseval's identity and Cauchy–Schwarz give

$$
\frac1N\sum_{a=0}^{N-1}|C(a)|^2
=\frac{\sum_x B_x^2}{P^2}
\le \frac{2}{P^2}\sum_\ell(Y-d/N)^2
\le\frac{2}{P}.
$$

Consequently at most $2N/(P\delta^2)=O(\log N/\delta^2)$ frequencies have $|C(a)|\ge\delta$. A polynomial number of uniformly sampled frequencies has negligible probability of finding an inverse-polynomial correlation as the bit length grows. This counting bound leaves open a specific frequency chosen arithmetically from $N$.

On four finite fixtures we scored all eligible primes. The four preselected public frequencies were $1,3,\lfloor\sqrt N\rfloor,2^{-1}\bmod N$. For comparison, the last column searches every unit frequency **after** using the known factors to label the data. It gives the strongest magnitude available to this test on each fixture. [Quadratic-phase checker](check_padded_quadratic_phases.py)

| $N$ | Eligible primes | RMS over all frequencies | Maximum of the four | Maximum over all unit frequencies |
|---:|---:|---:|---:|---:|
| 41,707 | 3,780 | 0.006573 | 0.005671 | 0.021261 |
| 230,689 | 18,068 | 0.003026 | 0.003610 | 0.010500 |
| 753,881 | 54,198 | 0.001738 | 0.003290 | 0.007115 |
| 1,379,303 | 94,931 | 0.001316 | 0.001803 | 0.004803 |

Both maxima decreased across these fixtures. The finite measurements leave the asymptotic size of the largest individual coefficient open. A reason to revisit this test would be an input-only rule that singles out a frequency with provable or independently replicated excess.
