# Paying for polynomial selection in a cubic number field sieve

Scoring 20 ordinary polynomials produced the lowest mean time to a verified factor in both independent cohorts. The second cohort put the signed modulo-4 search within 0.013 seconds of the fastest ordinary search on average. Across 156 runs the evidence for a persistent speed advantage from the splitting sign remains inconclusive. We proved a broader sign criterion and used it successfully in all eight allowed residue patterns.

## Equal search budgets

The first experiment compared seven policies on twelve fresh balanced Blum semiprimes, six at 96 bits and six at 104 bits. Each search scored 20 admissible cubics with Murphy's E. The fixed comparison polynomials are the ones used in the preceding project benchmark. All times cover polynomial generation and scoring, sieving, filtering, linear algebra, sign bookkeeping where applicable, and root extraction through a verified proper divisor. We used one pinned CPU and one timing per input and arm, in shuffled order. The comparison is with this project's small cubic prototype. [Frozen protocol](equal-budget-protocol.md) · [Implementation](bench_rotation_search.py) · [Previous benchmark](equation-and-character-comparison.md)

| First cohort | Mean time to factor | Mean sieve batches | Root attempts for 12 factors |
| --- | ---: | ---: | ---: |
| Fixed ordinary cubic, leading 1,000 | 2.053 s | 3.33 | 23 |
| Searched ordinary cubic, leading 1,000 | 1.945 s | 2.33 | 18 |
| Searched ordinary cubic, leading 961 | 1.973 s | 2.58 | 19 |
| Fixed signed cubic, modulo 8 | 2.297 s | 4.83 | 12 |
| Searched signed cubic, modulo 8 | 2.087 s | 3.17 | 12 |
| Searched cubic, modulo 4, ordinary roots | 2.116 s | 3.58 | 23 |
| Same cubic, roots chosen using the sign | 2.206 s | 3.58 | 12 |

The 20 scorings and selection averaged 9–11 milliseconds per input, depending on the arm. The geometric mean of fixed time divided by searched time for the ordinary leading-1,000 family was 1.055 (stratified bootstrap 95% interval 1.027–1.086, nine wins for search). For the signed modulo-8 family it was 1.096 (1.023–1.179, eight wins for search). The ratio of unrestricted leading-961 time to signed modulo-4 time was 0.903 (0.844–0.962), with three wins for the signed family. Modulo 4 supplied seven selected polynomials outside the old modulo-8 class. Its 20-candidate menu was not a superset of the old 20-candidate menu. Allowing more residue patterns therefore need not raise the winning score or the sieve yield. [First cohort data](../raw/smoothenum/equal_budget_rotations.jsonl)

All arms used the same square-root basis adjustment. The first pass through the cohort stopped after 72 completed runs because CADO 3.0.0 chose a row permutation its matrix dispatcher could not load. We verified the same matrix with the supported explicit column permutation and repeated the entire comparison. Only that complete pass enters the table. The follow-up used the same column setting. On a separate development polynomial, using 1,000 angles in our score implementation gave 7.32050 × 10⁻⁶ against 7.321 × 10⁻⁶ printed by native CADO. The frozen 128-angle protocol gave 7.29907 × 10⁻⁶ on that polynomial. This is a check on the numerical implementation. Smoothness and time-to-factor were measured independently with the native sieve. [CADO quadrature](https://github.com/cado-nfs/cado-nfs/blob/692ecb7e62f0f3bdab88ee44cc60b8ded0ea1a1b/polyselect/murphyE.cpp) · [Bai, Brent and Thomé on polynomial selection](https://arxiv.org/abs/1212.1958)

## Why the sign can admit more cubics

Let f have square leading coefficient L = 31², with f(m) = N, θ a root and δ = m−θ. Write −f(m−z) = Lz³ + uz² + vz − N. As before, N is a Blum semiprime, δ is totally positive, the polynomial is irreducible, and the discriminant is coprime to N. The odd-prime weights and the correction at 31 come from the earlier proof. Only the place above 2 changes. [Earlier sign proof](cubic-reciprocity-sign.md) · [Leading coefficient correction](square-leading-reciprocity.md)

**First relaxation.** Take u and v divisible by 4. We have L ≡ N ≡ 1 modulo 4, so δ³ ≡ 1 modulo 4. Thus δ ≡ (δ²)² modulo 4. The quadratic extension defined by a unit congruent to a square modulo 4 is split or unramified at 2. Indeed after dividing by that square the unit has the form 1+4t, and the equation for (√(1+4t)−1)/2 reduces to a separable Artin–Schreier equation. Modulo 2 the cubic factors as (z+1)(z²+z+1). A primitive linear row is a unit at the quadratic place. The linear place contributes its valuation times the bit indicating that the unique odd root of the shifted polynomial modulo 8 is 5. For this residue condition that root is either 1 or 5. This proves the same splitting criterion with a new, publicly computable contribution at 2. The previous modulo-8 construction fixed u=v=0 modulo 8. Here all four pairs in {0,4}² are allowed. [Dummit and Voight, Proposition 4.8](https://jvoight.github.io/articles/Dummit_Voight__2-Selmer_Group_and_Signatures_of_Units__PLMS_accepted_5_19_2018.pdf)

**Second relaxation.** Also admit u and v both 2 modulo 4. The linear branch still has δ ≡ 1 modulo 4 and uses the same rule. At the quadratic branch the reduction of δ has degree two over the field of two elements, so δ²+δ ≡ 1 modulo 2. The shifted equation gives δ³ ≡ −1 modulo 4 and −δ ≡ (δ²)² modulo 4. Thus the local Hilbert character of δ on units equals that of −1. On a unit x this is the rational 2-adic Hilbert character of its norm, by compatibility with the norm. Its sign is negative when the norm is 3 modulo 4. This branch can now affect the final gcd even though every primitive row is a unit there.

To recover the character of a square root before doing the algebraic extraction, use the 48 units of R = (ℤ/8)[w]/(w²+w+1). On x=a+bw, let h(x) be one when a²−ab+b² ≡ 3 modulo 4 and zero otherwise. Build a homomorphism e from the unit group to ℤ/4 with e(x²)=2h(x). Start by assigning this value on squares. It is well defined because any two roots of the same unit square differ by an element t with t²=1 in R. Writing t=1+2y gives y(y+1)=0 modulo 2, hence t is ±1 modulo 4 and h(t)=0. Extend from the subgroup of squares one coset at a time. For a representative x outside the current group set e(x)=h(x), which is compatible with the assigned value on x². The implementation checks every one of the 48² products. [Finite table](mixed_dyadic.py) · [Independent local checker](check_dyadic_rotations.py)

Hensel lifting picks the root of the shifted polynomial reducing to w in R. Map each row α=a−bm+bδ to that branch and subtract e(α) in the numerator of its previous bit (U−T)/2, taking T to include the linear dyadic valuation. Hilbert reciprocity applied to a row makes this numerator even. On a genuine square dependency with algebraic product S², the sum of e(α) modulo 4 is e(S²)=2h(S), exactly the missing character of S at the quadratic place. The sum of the row bits therefore still predicts a proper gcd on Blum semiprimes. The same rule acts on odd free scalar rows through their scalar image. This derivation covers eight coefficient patterns modulo 8. It makes no assertion about arbitrary cubics with ramified reduction at 2. [Hilbert reciprocity and norm characters](https://www.math.uci.edu/~krubin/preprints/spin.pdf)

We checked both dyadic branches directly with PARI's local Hilbert symbol in fields covering all residue patterns at N ≡ 1 and 5 modulo 8. The first four patterns gave 824 checked rows, including 112 negative linear-branch evaluations. The additional four patterns gave 823 rows, including 414 negative quadratic-branch evaluations. Their values were computed from exact prime ideals independently of the finite table. [Modulo-4 checks](../raw/smoothenum/rotation_dyadic_checks.jsonl) · [Additional patterns](../raw/smoothenum/rotation_mixed_checks.jsonl)

## Fresh cohort for the broader criterion

| Second cohort | Mean time to factor | Mean sieve batches | Root attempts for 12 factors |
| --- | ---: | ---: | ---: |
| Fixed ordinary cubic, leading 1,000 | 2.050 s | 3.08 | 19 |
| Searched ordinary cubic, leading 1,000 | 1.987 s | 2.50 | 21 |
| Searched ordinary cubic, leading 961 | 2.013 s | 2.83 | 19 |
| Searched signed cubic, modulo 4 | 1.999 s | 2.75 | 12 |
| Broader cubic family, ordinary roots | 2.068 s | 3.25 | 20 |
| Same broader family, roots chosen using the sign | 2.060 s | 3.25 | 12 |

The broader search chose a polynomial using the new quadratic-branch correction on four of twelve inputs. Across all twelve its choices covered all eight allowed residue patterns. Each signed run found a proper factor with the first actual square-root attempt. The factor appeared at the same dependency index in both arms that used the identical polynomial. Ordinary time divided by signed time on that polynomial had paired geometric mean 1.002 (bootstrap 95% interval 0.995–1.011). The ratio of unrestricted leading-1,000 time to broader signed time was 0.969 (0.929–1.018), with six inputs favoring each. The ratio of unrestricted leading-1,000 time to the narrower modulo-4 signed time was 0.995 (0.954–1.041), following 0.891 in the first cohort. On this second sample the narrower signed family effectively matched the ordinary search. The first cohort demonstrates how sensitive that comparison is to the inputs. The comparison of fixed to searched ordinary leading-1,000 time gave 1.028 (0.990–1.077), following 1.055 on the first sample. [Fresh cohort data](../raw/smoothenum/equal_budget_mixed_rotations.jsonl) · [Paired checks and intervals](summarize_rotation_search.py)

An alternative is to select the fastest-looking ordinary polynomial first and use the sign whenever that polynomial qualifies. Three of 24 winners in the two unrestricted leading-961 searches satisfied the broader sign conditions. Each of those three already split its input on the first native root attempt. This observation bounds the root attempts that particular policy could have saved on the recorded sample at zero. The finite-table construction enlarges the class on which the sign is exact. The remaining performance question is whether the sign can save work during relation collection or filtering, which occupy much more of these runs than trying extra roots. These measurements provide no improvement to the asymptotic exponent of the number field sieve.

The next investigation tested what it costs to produce a useful square when rows share a prescribed cofactor. It includes an independent enumeration on fresh inputs and a counting bound for short-window searches. [Forced cancellation and independent norm representations](forced-chord-cancellation.md)

## Reproduction

Run from the repository root with Python, gmpy2, python-flint, PARI/GP and the CADO 3.0.0 libraries on the loader path. The score adapter checks that the polynomial coefficients fit its signed 64-bit C interface. This holds throughout the two tested cohorts.

~~~sh
study=experiments/polylog_factoring_2026_11_30
cado_lib=/usr/local/lib/cado-nfs-3.0.0
python3 -B "$study/bench_rotation_search.py" "$cado_lib" > /tmp/rotation-first.jsonl
python3 -B "$study/bench_rotation_search.py" "$cado_lib" --cohort equal-budget-mixed-v1 --arms fixed open1000 open961 signed4 mixed mixed-sign > /tmp/rotation-second.jsonl
python3 -B "$study/summarize_rotation_search.py" /tmp/rotation-first.jsonl /tmp/rotation-second.jsonl
python3 -B "$study/check_dyadic_rotations.py" --gp gp
python3 -B "$study/check_dyadic_rotations.py" --mixed --gp gp
~~~
