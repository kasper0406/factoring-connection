# factoring-connection

AI-assisted research on the asymptotic complexity of integer factorization. Claude agents wrote the
code, proofs and notes; GPT-6.1-sol (Codex CLI) did literature sweeps and adversarial reviews.
Codex also authored the November 27 and 28 checkpoints, including their proofs and reference implementations.

> **Status:** the earlier main theorems are internal claims audited by AI referees, not human-refereed.
> The subexponential results share one chain of internal lemmas. The newer research-frontier notes
> explicitly distinguish reconstructed proofs, reported results, conditional reductions and open tasks.
> Treat these claims accordingly until an expert has checked them.

Notation: L_N[α, c] = exp((c + o(1))(log N)^α (log log N)^{1−α}).

## Square dependencies and multiplication constraints (2026-12-12)

[Research notes and reproducible checks](experiments/relation_bounds/README.md) examine when a short sieve window can contain a square dependency, which exceptional families yield a factor, and how much information a multiplication table must retain under approximation. The notes distinguish elementary arguments from deductions that assume recent preprints.

## Context

- **Heuristic:** the number field sieve runs in L[1/3, 1.923] (MNFS 1.902). Its running time rests on
  unproven smoothness assumptions.
- **Rigorous record:** L[1/2, 1] (Lenstra–Pomerance 1992). Lee–Venkatesan (2018) rigorously find a
  congruence of squares in L[1/3], but cannot prove it is non-trivial ("fruitfulness"), so their result
  does not give rigorous factoring.
- **Deterministic factoring.** Harvey and Harvey–Hittmeir established $N^{1/5+o(1)}$ bounds. Recent tensor-contraction preprints report deterministic $N^{o(1)}$ time. Shunia gives $2^{O(n/\sqrt{\log n})}$ for an $n$-bit input under the cited contraction result. [Rudich–Rousseau](https://hexagonmath.org/2610.00600v1) · [Shunia, Theorem 1](https://hexagonmath.org/pdf/2610.00711v1#page=1)

## Current research priority (2026-11-29)

Focus on the cost of an operation inside a general factoring algorithm. The [binomial window](experiments/polylog_factoring_2026_11_29/binomial-fourier-window.md) enlarges the set of coefficients that expose a factor, but the cost of computing one on hard inputs remains open. It is parked pending an algorithmic shortcut.

The multiplication-based search gives a concrete place to measure progress. A divisor with a prescribed binary prefix is a solution of the exact integer equation $de=N$ in the corresponding range. The published search recovers factors of arbitrary integers using these queries. For odd $N$, a low-bit solution $de=N\pmod {2^k}$ has exactly $2^h$ lifts through the next $h$ bits. Every lift of the odd $d$ uniquely determines a lift of $e$ by modular inversion. A succinct formula for these lifts still leaves the full integer equality and the operand bounds to enforce. The target is a cheaper way to impose those conditions on many candidates together, including the cost of building and composing the representation. [Existing cut-rank result and multiplication audit](notes/shared_collision_nov26.md#1-multiplication-counting-modulo-3) · [Shunia's deterministic factoring preprint](https://hexagonmath.org/2610.00711v1)

A useful comparison is Shunia's all-input reduction to deciding whether $I(m)=\sigma(m)/m>2$. The project previously cited it in the [winding-sum audit](experiments/polylog_factoring_2026_11_29/winding-square-prefix.md#verification-and-literature-boundary). Its coprime multipliers can place the comparison extremely close to 2. In fact there is already a polynomial-time coarse approximation. Strip the prime powers at primes at most $Y$, writing $m=fr$ with $f$ fully factored and coprime to $r$. Then $I(f)\le I(m)\le I(f)(1+1/Y)^t$, where $t=\lfloor\log r/\log(Y+1)\rfloor$ bounds the number of distinct remaining primes. Taking $Y\ge 2\operatorname{bitlength}(m)/\epsilon$ gives relative error at most $\epsilon$ for $0<\epsilon\le1$ in time polynomial in the bit length and $1/\epsilon$. On balanced $N=pq$, even $I(N^j)$ stays between $1$ and $(1-1/p)^{-1}(1-1/q)^{-1}=1+O(N^{-1/2})$ for every $j\ge1$. The exact sign on the tuned queries is the missing operation. [Shunia, Theorems 1.1–1.2](https://arxiv.org/abs/2611.34242)

## Research branch update (2026-11-28)

Two prescribed one-sided count comparisons decide Subset Sum on constructed odd inputs, even with their factorization supplied. On products of two distinct odd primes, the same comparison is deterministically equivalent to factoring. The remaining evaluator targets are the specific semiprime search path and the general reduction's sampled trials. [Current checkpoint and proofs](experiments/polylog_factoring_2026_11_27/README.md#which-clipped-comparisons-are-worth-evaluating)

The scaled quarter-bit reduction has a direct 1982 precedent. A literature comparison identifies the clipped-count classification and the two fixed binomial streams as the strongest candidates for separate results. [Prior work and open questions](experiments/polylog_factoring_2026_11_27/literature-novelty-audit.md)

## Research checkpoint (2026-11-28)

**Classical polynomial-time factoring remains open.** The November 28 round
reduced the broad general-input target to a modular signed row sum and
corrected the complete-recursion cost ledger.
[Research checkpoint](experiments/polylog_factoring_2026_11_28/README.md)

- **General randomized reduction.** One packed rank-two quadratic count modulo
  $2N$ suffices per sampled digit. A Hensel calculation evaluates each lower
  row in polynomial bit time and removes the explicit quotient range. The
  unresolved work is batching the signed incomplete row sum without listing
  $\Theta(\sqrt N)$ exceptional rows on balanced controls.
  [Modular reduction](experiments/polylog_factoring_2026_11_28/modular-gap-residue.md) ·
  [Row compression](experiments/polylog_factoring_2026_11_28/hyperbola-recurrence.md)
- **Corrected conditional cost.** The conservative full factorization uses
  $O(Cn^5)$ oracle residues and $O(Cn^6)$ local operations. It covers repeated
  factors and arbitrary odd composites, conditional on a polynomial evaluator.
  [Audit](experiments/polylog_factoring_2026_11_28/gap-proof-audit.md)
- **Deterministic public construction.** A falling-factorial coefficient
  exposes a proper divisor for every odd input with at least two distinct
  primes. Locating and computing the separating coefficient still costs a
  power of $N$. Its low-degree prefix is exactly batched trial division.
  [Proof and counterexample](experiments/polylog_factoring_2026_11_28/unscaled-window.md)

## Prior research frontier (2026-11-27)

**Classical polynomial-time factoring remains open.** The November 27 checkpoint
collects the latest proofs, reference evaluators, and reproducible experiments.
[Research checkpoint](experiments/polylog_factoring_2026_11_27/README.md)

The November 27 audit verified the general reduction's correctness and polynomial query ledger, while locating its unresolved work in a clipped modular-hyperbola gap evaluator. A separate hardness proof rules out a generic exact evaluator for arbitrary affine root windows unless standard counting-complexity classes collapse. The special unscaled window and the relaxed gap remain open. [Audit and current priorities](experiments/polylog_factoring_2026_11_27/README.md)

- **General factoring.** A randomized reduction uses one gap comparison per sampled
  digit. Each comparison counts integer points in a bounded 10-dimensional
  polytope with one rank-two quadratic equation. It handles repeated prime
  factors. A polynomial-bit-time evaluator for the comparisons remains open.
  [Single quadratic count](experiments/polylog_factoring_2026_11_27/single-quadratic-count.md)
- **Deterministic reduction.** For each odd modulus, signed disk counts modulo 4
  at one common discriminant and cutoff suffice to split inputs with at least
  two distinct prime factors. The query forms lie in one public cyclic class
  subgroup. [Fixed-discriminant reduction](experiments/polylog_factoring_2026_11_27/fixed-discriminant-split.md) ·
  [Cyclic class encoding](experiments/polylog_factoring_2026_11_27/cyclic-class-queries.md)
- **Balanced semiprime reference evaluator.** Tangent batching inside public
  discriminant progressions computes the fixed-cap moment in expected
  $N^{2/5+o(1)}$ bit operations. It reproduced the published 36-bit trace and
  divisor. [Analysis and evaluator](experiments/polylog_factoring_2026_11_27/tangent-progressions.md)

## Prior research frontier (2026-11-26)

**Classical polynomial-time factoring remains open.** On a balanced semiprime,
one weighted residue from one public disk now suffices for a verified divisor,
with at most one ordinary integer square root. For general integers, a separate
reduction uses mod-4 counts on explicit primitive forms with larger discriminants.
The main research question is how to compute either residue from unfactored
input in polynomial bit time. The canonical-grid project targets a separate,
conditional almost-all $N^{1/8}\operatorname{polylog}N$ bound.

| Direction | Latest result / missing step | Details |
|---|---|---|
| **Balanced semiprimes, single absolute moment** | On the public near-square branch, the sum of positive $w$ modulo $N$ at the full cutoff gives a divisor without a shell search or class lifting. The square-residue join still scans 7,467,686 candidate coordinates on the 36-bit fixture. | [Proof and worked example](experiments/ellipse_aggregate/weighted_recurrence_single.md) · [Independent audit](experiments/ellipse_aggregate/weighted_recurrence_single_audit.py) |
| **General integers, counts mod 4** | One odd-parity child locates a nontrivial square root of unity. The reduction handles even factors, multiple distinct odd factors and prime powers. The public reference evaluator factored all integers through 2,000. | [Reduction, cost and branch requirements](experiments/ellipse_disk_mod8/general_scope.md) · [Root-prefix floor sums](experiments/ellipse_disk_mod8/native_dyadic.md) |
| **Single central binomial coefficient** | For $p<q<2p$, the coefficient at $B=\lfloor\sqrt N\rfloor$ exposes $q$ by a gcd. The tested small cyclic projections lose this property. | [Proof and counterexamples](notes/direct_split_poly.md) |
| **Canonical index** | One hidden quadratic-form minimum per prime/root branch. Reported band coverage would yield $N^{1/8}\operatorname{polylog}N$ if that minimum were efficiently computable. The coverage audit and native evaluator remain open. | [Shared collision and canonical index](notes/shared_collision_nov26.md) |
| **Public ellipse count** | Bounded mod-16 queries recover the hidden squared ideal class. Class lifting and the cost of evaluating the queries remain separate. Class and norm-level enumeration are parked for the polylogarithmic goal. | [Ellipse reduction and ambiguity](notes/shared_collision_nov26.md#4-public-ellipse-count-and-squared-class-decoding) · [Decision and reopening test](experiments/ellipse_disk_mod8/class_trace.md) |
| **Whole-disk parity** | Parity of the positive disk with up to two y-bit filters suffices to extract a factor. A Boolean decision diagram handles all norm levels simultaneously; intermediate carry diagrams still dominate. | [Parity reduction and benchmark](experiments/ellipse_disk_mod8/README.md), [which translation identities already expose a factor](experiments/ellipse_disk_mod8/translation.md) |
| **Centered form recurrence** | Ordinary signed counts mod 16 on explicitly changed forms suffice for factoring in O(log N) queries. The native traversal still enumerates primitive directions. A 35-bit control has one mixed hit among 8,192 inequivalent locally soluble forms. | [Recurrence, scope and checks](experiments/ellipse_disk_mod8/centered.md) |
| **Norm-N shell, all slopes** | A rational bisector and batched linear products distinguish the 8,192-slope fixtures. For Δ of size N^{1/2+o(1)}, B=1 costs N^{1/8+o(1)} including discriminant preparation. A counting bound rules out almost-all coverage by shallow ℓ=1 prefixes. | [Algorithm and coverage proof](experiments/ellipse_disk_mod8/bisector.md) |
| **Whole-prefix factor decision** | A public list of classes whose squares have a reduced minimum in the desired interval suffices to find a divisor or certify the interval empty. The current list builder scans the proposed minima. A batched verifier works for square and nonsquare minima. | [Decision, candidate budget and local obstruction](experiments/ellipse_disk_mod8/class_prefix.md) |
| **Selecting the prime class** | On the near-square ℓ=1 branch, any selector confined to reduced prime-class minima below N^{1/4−ε} has vanishing coverage. A rational-approximation shortlist found 14/96 fresh inputs. The shortlist misses typical-sized minima. | [Proof, blind benchmark and cutoff fixture](experiments/ellipse_disk_mod8/class_selection.md) |
| **Rectangles of norm levels and rows** | Discriminant projection and cancellation across square multiples reproduce the 47-bit residues 0 and 4 and recover a factor. The remaining parity work is concentrated on primitive nonsquare levels above B/4. The seed scan already costs at least B. | [Algorithm, cost and checked cutoffs](experiments/ellipse_disk_mod8/rectangle_rays.md) |
| **Primitive nonsquare band** | Below √Δ/2 each mixed lattice has at most one direction up to sign and scaling. Grouping possible levels in a smaller discriminant and verifying targeted roots reproduced the 581/582 transition. Two prime-discriminant controls isolate the remaining bulk-summation problem. | [Proof, comparisons and prime-discriminant fixtures](experiments/ellipse_disk_mod8/conductor_band.md) |
| **Class-character sum for the band** | One finite-field trace reproduces the 578/579 transition and five reproduce 280/281. Constructing their inputs still visits every inverse pair of classes. Two public inputs share all lower-order traces and disagree at 281. | [Formula, counterexample and one-bit test](experiments/ellipse_disk_mod8/class_trace.md) |
| **One bit at discriminant −59** | The public cubic Jacobi symbol always equals 1. A quartic has exactly one root modulo $N$ for bit 1 and zero or sixteen for bit 0. Two shifted norm-Jacobi symbols have vanishing advantage. Computing the quartic root parity efficiently is open. | [Reciprocity proof and 320 controls](experiments/ellipse_disk_mod8/cubic59.md) |
| **Level-59 modular symbols** | Summing continued-fraction paths to all $b/N$ gives the exact quartic bit from $N$ alone. All seven tested fast endpoint values coincide on a triple with zero, one and sixteen roots. The evaluator still visits $N$ endpoints. | [Hecke identity, cost and collision](experiments/ellipse_disk_mod8/manin59.md) |
| **Transfer to growing discriminants** | Cubic-character bits determine the hidden class modulo cubes up to inversion. Two or three oracle queries recover the full inverse pair at $-4027$. At $-1579$ every cubic bit agrees on two different minima. The direct near-square cubic catalogue has vanishing coverage. | [Decoder, counterexample and coverage bound](experiments/ellipse_disk_mod8/growing59.md) |
| **Weighted prefix method** | The earlier $O(\log N)$-query reduction uses squared-coordinate sums. Two exact evaluators factor all 560 small balanced test pairs. | [End-to-end CLI and measured costs](experiments/ellipse_aggregate/README.md) · [Prefix moment proof](experiments/ellipse_row_batches/README.md) |
| **Multiplication network (secondary)** | Normalized divisor-prefix count mod 3 suffices on semiprimes, but branch duplicates and intermediate state size must be handled. Cut-rank obstruction; masked-product local counts; reported G^{3/4+o(1)} short-list collision evaluator needs proof/cost audit. | [Network and grid](notes/shared_collision_nov26.md) |
| **QRP / hidden conductor (parked)** | Local-character oracle, conductor wheels, class-number and Jacobi-prefix identities; variable-endpoint parity factors mixed semiprimes. No efficient conductor decoder or aggregate known. | [QRP and interval targets](notes/qrp_conductor_nov26.md) |
| **Smooth decoding / binomial midpoint (paused)** | Tested jump and local-state mechanisms stalled; unrestricted adaptive decoding and a native single-index evaluator remain open. | [Priorities and negative results](notes/research_roadmap_nov26.md) |

Start here: [prioritized research roadmap](notes/research_roadmap_nov26.md) and
[experiment provenance and checks](experiments/nov26_consolidation/README.md).
The fresh exact checks include 12,697 reduced-form decodings, 700 grid-block
checks and 40 direct ellipse queries on the two ambiguity examples.
Original late-stage scratch files were not recovered; the new notes mark
reported asymptotic results separately from reconstructed proofs and checks.
The [global ellipse experiments](experiments/ellipse_global/README.md) give the finite
Fourier identity, the clipped-row reduction and exact class lifting with factored
discriminant. The [row experiments](experiments/ellipse_row_batches/README.md)
include 1,586 independently checked shells and 6,188 interval checks on the two
preserved collision inputs and a replacement cohort of 192 balanced semiprimes.
Neither these results nor the earlier model barriers settle general factoring.

## Top findings

**Rigorous randomized factoring** (Las Vegas, complete factorization of every N).

| Result | Bound | Audit | Where |
|---|---|---|---|
| **Theorem A** | L_N[1/2, c] for every c > 1/√2 (0.919 at degree 9) | 5 blind referees: accept with fixes | [`paper2/`](paper2/main.tex), [`thmA_proof`](notes/thmA_proof.md), [`thmA_audit`](notes/thmA_audit.md) |
| **Theorem RA + Cor. P** | L_N[1/2, o(1)] (recursive shape test) | 3 blind referees: accept with fixes | [`recurse`](notes/recurse_results.md), [`auditRA`](notes/auditRA_audit.md) |
| **Theorem U** | **L_N[2/5, c]** for a finite c | 4 blind referees: accept with fixes | [`lv5unif`](notes/lv5unif_results.md), [`auditU`](notes/auditU_audit.md) |
| **Theorem U-MF** (new) | **L_N[2/5, c]**, c ≈ 9.45 at C_γ = 0; self-contained, and **no unpublished input** (integer multiplier plus Design MF remove every BV-type estimate, Drappeau Lemme 5 and Harper's preprint) | GPT-6.1-sol adversarial: accept with minor fixes; Opus proof critic: accept with fixes (~80% each); literature critic applied (extends Lee–Venkatesan 2018 §6) | [`mfU_theorem`](notes/mfU_theorem.md), [`mfU`](notes/mfU_results.md) |
| **Theorem 2L-final** | **L_N[α] for every α ∈ (3/8, 2/5)**, and **L_N[3/8]** under a design constraint (two-level descent; Theorems AB/AB₂, RAT, U′, DC) | Blind audit [`audit2L`](notes/audit2L_audit.md): **accept with fixes** (window ~70%, 3/8 ~55%). The audit found and repaired a fatal-if-unfixed gap (RAT-2 parent filter, Lemma SPR-P′); one write-up gap is open (U′ under DW asserted). **Theorem 2L-MF** ([`mf2L`](notes/mf2L_results.md)) removes Drappeau Lemme 5 / Harper's preprint, using Harper Compositio 2016 Prop 2 and Drappeau CJM 2015 Props 2.9/2.13 (codex re-check 92%, relative to the internal chain) | [`thmAB`](notes/thmAB_results.md), [`c12rat`](notes/c12rat_results.md), [`c12alg`](notes/c12alg_results.md), [`pc3`](notes/pc3_results.md), [`uprime`](notes/uprime_results.md) |
| **Theorem DL** | discrete logs in F_p^*: L_p[1/2, c] for every c > 1/√2 (previous record L[1/2, √2], Pomerance 1987) | GPT-6.1-sol + 2 Opus critics | [`dlog`](notes/dlog_results.md) |
| **Theorem DL25** | discrete logs in F_p^*: **L_p[2/5, c]** | GPT-6.1-sol + 2 Opus critics | [`dlog25`](notes/dlog25_results.md) |

**Deterministic factoring** (exponential regime).

| Result | Bound | Where |
|---|---|---|
| **Theorem AV** | always factors, **average N^{1/6}·polylog** over balanced semiprimes, worst case N^{1/5} | [`avgtime`](notes/avgtime_results.md) |
| **Theorem D′** (+ 4th moment) | N^{1/6+5ε/12}, factors all but N^{−ε} of balanced semiprimes | [`dcltheorem`](notes/dcltheorem_results.md), [`sieve2d`](notes/sieve2d_results.md), [`paper/`](paper/main.tex) |
| **Theorem R** | the worst case reduces to a covering statement; coverage exponent c > 3/8 would give worst case below 1/5 | [`dchworst`](notes/dchworst_results.md) |

**Other results worth reusing:**
- #E(Z/N) for one fixed curve factors every good N (Theorem EXT, [`tracedata`](notes/tracedata_results.md)).
- Point counts of modular curves factor N: #X_0(N)(F_{ℓ²}) and #X_1(N)(F_ℓ) ([`geometry`](notes/geometry_results.md)).
- Dedekind sums and Salié sums mod N are factoring-equivalent ([`newfamily`](notes/newfamily_results.md)).
- Addition in the prime-exponent representation ⇔ factoring ([`factorbits`](notes/factorbits_results.md)).

## Key ideas (for anyone picking this up)

1. **Dixon descent removes fruitfulness.** Descending a *random square* rather than a fixed target makes
   the congruence non-trivial with probability ≥ 1/2. This is the step Lee–Venkatesan lacked; it is what
   costs the exponent (2/5 instead of 1/3).
2. **Relation supply from moments.** First and second moments come from smooth-modulus Bombieri–Vinogradov
   (Drappeau), divisor switching plus the large sieve, and an N·w multiplier that spreads forced
   residues. Batch smoothness replaces HECM, and recursion factors the split halves.
3. **Explicit-error, degree-uniform estimates** take one-level descent from 1/2 down to 2/5. The floor is
   the balance between split acceptance (log N)^{−2k} and norm exponent c/√k.
4. **Multi-level descent by union bound** (Prop UB, Prop DC). A child dies with small probability if
   pair-only conditional variances are small. This avoids joint control of one polynomial at ~d^{3/2}
   points, which earlier work (`nested`, `escapeR2`) took to be necessary. j levels give exponent
   (j+1)/(3j+2).
5. **Hybrid restricted BV** (Lemma 8.5H): B-smooth moduli, B₂-smooth values, normalised by the density of
   the actual modulus family.

Weakest link: the relation-supply chain (LD*, L2_fam, Lemma 8.5′). Lemma 8.5′ uses Drappeau 2015,
Lemme 5, whose proof cites Harper's unpublished preprint. **Theorem U-MF avoids all of this for L[2/5].** With an
integer multiplier, F(P₀) mod G(P₀) is uniform, so smoothness is an interval density (Lemma OP). Its external inputs
are all published, numbered theorems ([`mfU_theorem`](notes/mfU_theorem.md) is written for a human referee).
Theorem 2L-MF does the same for L[3/8], but through different published inputs. Only Theorems A/RA still use
Lemme 5.

## What blocks further progress (summary)

Full list, phase by phase: [`BARRIERS.md`](BARRIERS.md). These are model theorems, not lower bounds.

- **Rigorous below 2/5.** One-level designs stop at 2/5 (Prop R2). The two-level route reaches 3/8 (Theorem 2L-final, audited: accept with fixes); 4/11 is borderline.
  Depth ≥ 4 fails because the required precision falls below the natural covariance. Rigorous L[1/3]
  needs ERH plus a far stronger all-target supply (`nested` Theorem NR).
- **Heuristic below L[1/3] or MNFS 1.902.**
  - Resultant and area theorems: N² | disc.
  - Size–entropy law: every direct target is poly-time factoring in disguise ([`suffmap`](notes/suffmap_results.md)).
  - Constructing smooth numbers near kN costs L[2/3] per output for every constructor class tried
    (decoders, lattices, adaptive CRT, navigation).
- **Leaks without smoothness.** Every known way to make p and q behave differently is a group order
  (smoothness), an archimedean approximation (exponential) or a quadratic genus symbol.
  - Proved in formal models: pure algebra (Theorem PT), N-dependent exponents, AC⁰ on the bits of N,
    reciprocity invariants.
  - Searched without success: class groups, continued fractions, geometry, elliptic-curve traces.
  - Open only in narrow corners: deterministic depth-≥2 exponent gates; single-curve traces a_N.
- **Unexpected connections (phase 28).** A survey of about 300 connections across 40 fields (Langlands, K-theory,
  harmonic analysis, random matrices, knots, homotopy theory, tilings, operator algebras, ML, …) found none that gives
  faster factoring. They fail by seven recurring mechanisms ([`connections_results`](notes/connections_results.md)).
- **Factoring-equivalent invariants as new views (phase 29).** 55 invariants (φ, σ, class counts, K-groups, modular
  coefficients, class numbers, …): no native algorithm beats factoring. Native costs are N^{1/3}–N^{1/2} for divisor
  types and N^{1/5} for analytic ones; proved barriers hold only in restricted models (Prop TRI, LOC, Theorem LIN).
  The cleanest open view: one coefficient a_f(N) of a fixed non-CM cusp form ([`native_results`](notes/native_results.md)).
- **Deterministic.** Subexponential under ERH reduces to one constructive lemma, DSR, and every black-box
  derandomiser fails on it. The worst case below N^{1/5} needs coverage with λ < J^{1/4}.

## Open problems, ranked

1. **Close the audit's open item for 2L-final:** write out Hyp U′ under design DW; its leading-order checks pass
   ([`audit2L`](notes/audit2L_audit.md)).
2. **Merge the audit repair into one clean write-up:** 2L-final + audit2L's Lemma SPR-P′ + mf2L's published-input route,
   as a referee-ready note like [`mfU_theorem`](notes/mfU_theorem.md).
3. **Human refereeing of [`mfU_theorem`](notes/mfU_theorem.md).** It is the cleanest, self-contained candidate.
4. **NFS fruitfulness ⇒ rigorous L[1/3, 1.923].** Mixing descended rows into the matrix gives fruitfulness, but one such
   row costs as much as an L[1/3] descent ([`fruit`](notes/fruit_results.md), Theorem HYB). Sufficient: Conjecture F, or
   a rigorous L[1/3] single descent plus multi-row absorption.
5. **Three-level descent (4/11),** which is borderline by the same route ([`pc3`](notes/pc3_results.md) §7.5).
6. **Deterministic worst case below N^{1/5}.** Phase-discarding estimates provably miss by a saving of 7/25 vs 4/25
   ([`cov38b`](notes/cov38b_results.md) Theorem B). This needs phase-retaining multilinear estimates.

## Repository map

| Path | Contents |
|---|---|
| `paper2/` | Private draft preprint: Theorem A, RA/P, DL (54 pp, `tectonic paper2/main.tex`) |
| `paper/` | Draft paper: Theorem AV, D′, R, T1 (exponential regime) |
| `notes/` | One `*_results.md` per work item (verdict first), pre-registrations `*_prereg.md`, audits `*_audit.md` |
| `BARRIERS.md` | Detailed barrier map, phase by phase |
| `STATUS.md` | Chronological log of all phases and agent ownership |
| `APPROACHES.md` | Catalogue of everything tried, with verdicts |
| `src/`, `tests/` | Python code per work item; pytest suite |
| `codex/` | GPT-6.1-sol prompts and outputs; `codex/run.sh` wrapper |
| `lean/`, `leanA/` | Lean 4: D′ lemmas; conditional Theorems A/RA/P. Cost assembly and glue are proved; FM, LD* and 4 published theorems are hypotheses; checked by Comparator --paranoid and 6 kernels. See [`leanA_results`](notes/leanA_results.md) |
| `experiments/` | Configs, raw JSONL, summaries |

**Rules the agents followed:**
- exact arithmetic;
- operational code sees only N;
- a status label on every claim;
- pre-registration before experiments;
- every theorem reviewed by GPT-6.1-sol and an independent Opus critic.

## Running

```bash
python3.12 -m venv .venv && .venv/bin/pip install sympy gmpy2 python-flint numpy pytest
.venv/bin/python -m pytest -q          # full suite
```

Every results note ends with the commands that reproduce its experiments. The git history was
rewritten once to drop a 110 MB file; old pre-registration SHAs map via
[`COMMIT_SHA_MAP.md`](COMMIT_SHA_MAP.md).
