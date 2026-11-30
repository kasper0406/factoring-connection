# Which equations help a sieve dependency produce a factor?

A reciprocity law predicts whether a completed square dependency in certain cubic number field sieves will split a Blum semiprime. Across three paired comparisons, it reduced algebraic square-root attempts from 69 to 36 for 36 verified factors. The best-performing modification allowed even algebraic norms. On twelve fresh inputs, that cubic with the sign took 2.160 seconds on average, compared with 2.353 seconds for our previous signed cubic and 2.062 seconds for the project's ordinary polynomial. The measured gains came from the choice of equation. Root selection on its own gave essentially equal total times on identical polynomials.

## What the sign establishes

For a sieve row, the sign is one bit computed from its rational and algebraic norm factorizations. Add the row bits modulo two across a dependency whose products really are squares. If both prime factors of the input are 3 modulo 4, an odd sum guarantees that the final gcd produces a proper divisor, and an even sum guarantees a trivial gcd. This tells us which dependency to spend a root extraction on. The bit places no restriction on including an individual zero-bit row in a successful dependency. It also leaves the parity matrix and its dimension intact.

An independent exact check evaluated all 108 square dependencies from nine 64-bit Blum semiprimes. All 57 negative-sign cases split and all 51 positive-sign cases gave a trivial gcd. Three control inputs with both primes 1 modulo 4 had only positive signs, including for 15 proper splits, as predicted. A separate construction using Gaussian quartic reciprocity classified 384 exact dependencies on a family of inputs with a supplied root of a fixed cubic. The per-input Hilbert construction provides its own root. Both constructions use classical reciprocity laws. The literature search established the ingredients and left priority for this particular use unresolved. [Monic proof and exact checks](cubic-reciprocity-sign.md) · [Correction for a square leading coefficient](square-leading-reciprocity.md) · [Gaussian construction](gaussian-cubic-complement.md) · [Friedlander, Iwaniec, Mazur and Rubin, §2](https://www.math.uci.edu/~krubin/preprints/spin.pdf)

## Timed runs to a verified factor

Each cohort used twelve fresh balanced Blum semiprimes, six at 96 bits and six at 104 bits. CADO 3.0.0 ran the stages from polynomial construction to a verified divisor on one pinned CPU. Each input had one run per arm, with their order shuffled. The benchmark used the first sieve prefix accepted by the filter and fixed sieve bounds. All arms used the same square-root basis adjustment to select an odd lifting prime. Timing includes the basis conversion, reading the rows and computing the sign. The leading-1,000 polynomial is the project's in-house baseline. [Design and implementation choices](cubic-root-choice-plan.md) · [Benchmark](bench_cubic_root_choice.py)

| Fresh cohort | Equation and root choice | Mean time to factor | Mean sieve batches | Root attempts over 12 factors |
| --- | --- | ---: | ---: | ---: |
| 1 | Previous leading-1,000 polynomial | 2.080 s | 3.58 | 30 |
| 1 | Unrotated monic cubic | 2.047 s | 3.58 | 19 |
| 1 | Rotated monic cubic, ordinary | 3.010 s | 9.50 | 21 |
| 1 | Same monic cubic, sign selected | 2.971 s | 9.50 | 12 |
| 2 | Previous leading-1,000 polynomial | 2.103 s | 3.50 | 21 |
| 2 | Unrotated leading-961 cubic | 2.303 s | 4.92 | 18 |
| 2 | Rotated leading-961 cubic, ordinary | 2.448 s | 5.33 | 26 |
| 2 | Same leading-961 cubic, sign selected | 2.455 s | 5.33 | 12 |
| 3 | Previous leading-1,000 polynomial | 2.062 s | 3.83 | 23 |
| 3 | Earlier leading-961 cubic, sign selected | 2.353 s | 5.25 | 12 |
| 3 | Even-norm leading-961 cubic, ordinary | 2.156 s | 4.08 | 22 |
| 3 | Same even-norm cubic, sign selected | 2.160 s | 4.08 | 12 |

On the identical monic polynomial, the paired geometric mean of ordinary time divided by sign-selected time was 1.011, with a stratified bootstrap 95% interval of 0.993–1.037. On the identical leading-961 polynomial it was 0.998 (0.985–1.011). Guided selection won six of twelve time comparisons in each cohort. Its bookkeeping cost averaged about 19 ms per input. The previous polynomial was faster on ten of twelve inputs in the first cohort and eleven of twelve in the second. The ratios of previous time to guided time were 0.741 (0.665–0.814) and 0.867 (0.812–0.924). These intervals describe input-to-input variation under this particular timing protocol. There were no repeat timings within an arm. [Monic raw measurements](../raw/smoothenum/cubic_root_choice_times.jsonl) · [Square-leading raw measurements](../raw/smoothenum/square_root_choice_times.jsonl)

## Recovering powers of two

One drawback of the first two rotations can be proved exactly. They make 2 inert in the cubic field, so the algebraic norm of a primitive row is always odd. For the third cohort write θ for the algebraic root, δ=m−θ and require the shifted polynomial −f(m−z) to equal z³−N modulo 8. We used leading coefficient 31², which is 1 modulo 8. Its coefficient at z³ therefore satisfies the same congruence as a monic cubic. The polynomial at 2 now has distinct factors of degrees one and two, and irreducibility over the rationals is checked separately. The sign remains computable.

Indeed δ³ is N modulo 8, so δ/N has the same class as the square δ⁻² modulo 8. In each dyadic completion, a unit congruent to a square modulo 8 is a square. For N congruent to 1 modulo 8 the dyadic character is trivial. For N congruent to 5 modulo 8 it is the unramified quadratic character at the linear place and becomes trivial at the degree-two place. A primitive row a−bθ is always a unit at the degree-two place. The correction to the negative-character count is therefore precisely the exponent of 2 in the homogeneous norm when N is 5 modulo 8, and zero otherwise. The pole at 31 has the same formula as in the earlier square-leading cubic.

Under uniform sampling of primitive 2-adic coordinates, one of the three possible nonzero residue pairs has even algebraic norm. The linear root at 2 is simple, so the probability of divisibility by 2^k is 1/(3·2^(k−1)) for k≥1. The expected valuation is 2/3, up from zero. This is a local statement about unconditioned primitive coordinates. The time experiment also includes the effect of the rotation on coefficient sizes and roots at other primes.

In the third cohort the new cubic beat the earlier signed cubic on nine of twelve inputs, with a geometric mean ratio of earlier time to new time of 1.079 (bootstrap 95% interval 1.012–1.145). Sieve batches dropped from an average of 5.25 to 4.08. The ratio of the previous leading-1,000 baseline time to the new guided time was 0.948 (0.875–1.015), with the baseline faster on nine inputs. Ordinary time divided by guided time on the identical even-norm cubic was 0.998 (0.991–1.004), with each faster six times. The first inspected dependency that gave a proper factor had the same index with either selection strategy on all 36 comparisons across the three cohorts. Each guided strategy required exactly one actual root extraction per input. [Even-norm measurements](../raw/smoothenum/even_root_choice_times.jsonl) · [Validation and paired summaries](summarize_cubic_choice.py)

The next experiment I would prioritize is an equal-budget polynomial search. Enumerate rotations satisfying the sign condition and rank them by the existing NFS measure of expected smooth relation yield, Murphy's E. Compare against an unrestricted search with the same number of candidates and charge both searches to time-to-factor on fresh inputs. The earlier comparisons used a fixed rotation per family. They provide evidence that changing a local condition can improve collection, while leaving open whether optimizing the constrained family pays for the sign. These experiments give no improvement in the asymptotic complexity of factoring. [Bai, Brent and Thomé on optimizing NFS polynomial roots](https://arxiv.org/abs/1212.1958)

The follow-up measured that search and tested two weaker conditions at 2. [Equal-budget rotations and verified factors](equal-budget-rotations.md)

## Trying different equations for short dependencies

The parallel equation experiment compared five generators at a common budget of 8,192 candidates on each of twelve 40-bit and twelve 52-bit inputs. Among two-row methods, continued-fraction convergents to √N performed best. They gave eleven verified two-row splits on the twelve 52-bit inputs, with a median of 4,229 generated candidates. Ordinary values near √N gave zero two-row splits at the same budget. Letting ordinary CFRAC elimination combine an unrestricted number of the same convergents split all twelve, with a median of 863 candidates. These counts measure generated candidates. We did not time the five implementations against one another. The small residuals of convergents and their use for factoring go back to Morrison and Brillhart. [Five-way comparison](equation-pair-results.md) · [Morrison and Brillhart](https://doi.org/10.1090/S0025-5718-1975-0371800-5)

## How early is the NFS sign available?

The general recipe uses the factor lists of an accepted relation. A Jacobi shortcut also resolved the sign on 3,666 of 7,154 accepted rows with a composite cofactor after trial division through 1,200, while keeping that composite unsplit. Overall it recovered the sign on 7,782 of 11,270 accepted rows. This retrospective test does not give the fraction of raw candidates that can be discarded. The sign applies to a combination of rows, and an individually even-labelled row may be needed to complete a splitting dependency. [Masked evaluation](cubic-reciprocity-sign.md#before-residual-cofactor-factorization)

## Reproduction

The three cohorts were designed in sequence, each with its own frozen polynomial choice and seed. The two independent variables of interest are how cheaply the polynomial supplies dependencies and how much work its sign saves after the matrix is built. Compare arms on the same inputs within each cohort. CADO 3.0.0 shared libraries should be on the library path. Python needs python-flint and gmpy2.

~~~sh
study=experiments/polylog_factoring_2026_11_30
raw=experiments/raw/smoothenum
cado_lib=/usr/local/lib/cado-nfs-3.0.0
python3 -B "$study/bench_cubic_root_choice.py" "$cado_lib" > /tmp/monic.jsonl
python3 -B "$study/bench_cubic_root_choice.py" "$cado_lib" --cohort square-comparison-v1 --arms old square srotate stag > /tmp/square.jsonl
python3 -B "$study/bench_cubic_root_choice.py" "$cado_lib" --cohort even-comparison-v1 --arms old stag even even-tag > /tmp/even.jsonl
python3 -B "$study/summarize_cubic_choice.py" /tmp/monic.jsonl /tmp/square.jsonl /tmp/even.jsonl
python3 -B "$study/verify_equation_pair_rules.py" "$raw/equation_pair_rules.jsonl"
~~~
