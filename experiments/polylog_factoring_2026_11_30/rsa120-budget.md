# Thirty-minute progress on RSA-120

## Measured results

The model led the early progress count on RSA-120. CADO's default passed it late in collection. All three runs finished below the native filtering threshold at both cutoffs. No run produced a factor.

| Deadline and policy | Unique relations | Large-ideal combinations, primary | Large-ideal combinations, all rows | Rows left after native singleton removal |
|---|---:|---:|---:|---:|
| 30 min from startup, default | 667,866 | 5,195 | 5,195 | 13 |
| 30 min from startup, automatic | 675,399 | 5,605 | 5,605 | 12 |
| 30 min from startup, LLM | 716,945 | 5,700 | 5,700 | 12 |
| 30 min of sieving, default | 1,108,108 | 8,607 | 8,607 | 21 |
| 30 min of sieving, automatic | 972,259 | 8,059 | 8,060 | 14 |
| 30 min of sieving, LLM | 1,043,369 | 8,249 | 8,249 | 16 |

The primary metric counts independent combinations of relations that cancel every large prime ideal using rows with at most two such labels. Smaller prime ideals still impose constraints. The 30-minute cold-start capture left 19 min 16 s of sieve time after setup. At that cutoff the model led the default by 9.7% and the automatic rule by 1.7%. After 30 minutes of sieving, the model trailed the default by 4.2% and led the rule by 2.4%. Native filtering rejected every set. The six filtered results, the independent norm checks for the full runs, and the count of complete rows recovered from each final batch are recorded in the [audited results](../raw/smoothenum/rsa120_budget_results.json).

![Large-ideal combinations over the three timed sieve runs](../raw/smoothenum/rsa120_budget_progress.png)

The model selected polynomial C and kept width I=12 in all three updates. Replaying the automatic rule on the model’s exact pilot observations reproduces all four choices. The live automatic control also selected C, then chose widths 11, 12 and 11 as its search reached different special-q ranges. There was appreciable variation between cores. Before the first rotation, the same 13 complete C/I=12 units took a median of 1.33 times as much native CPU time on the automatic arm’s core as on the model arm’s core. All arms rotated across the same three cores. The model chose among native candidates and widths provided to it. [Complete pilot and sieve trace](../raw/smoothenum/rsa120_budget_trace.jsonl)

There is a smaller effect worth isolating. On the shared ordinary interval `600,000 ≤ q < 750,000`, using width 12 throughout, C produced 8,157 combinations in 1,652 native CPU seconds. The default polynomial A produced 8,055 in 1,672. That is a 2.5% yield advantage per native CPU second on this interval, before pilot costs. This same-range comparison uses one modulus, and the trajectories cross in the timed comparison.

The common polynomial search used 634.15 elapsed seconds and 2,083.7 CPU seconds. Preparing the three production factor bases took 4.09 additional elapsed seconds. In the 1,800-second collection runs, local CPU use was 1,787.6 s for the default, 1,788.6 s for the automatic rule, and 1,794.8 s for the model. Model latency was on the clock, with inference on separate hardware. No Anthropic credits were used. Exact post-run audits were outside both deadlines. The controlled default uses the common 2,000-wide work unit described below.

## Prospective comparison

Use RSA-120, the public 397-bit integer
`227010481295437363334259960947493668895875336466084780038173258247009162675779735389791151574049166747880487470296548479`.
CADO-NFS has published a 1.9-hour RSA-120 run on 16 older hardware threads. A separate six-core desktop report gives 57 min 19 s. Use only the modulus. [CADO-NFS timings](https://cado-nfs.gitlabpages.inria.fr/) · [Desktop timings](https://hermann-sw.github.io/RSA_numbers_factored/cado-nfs/)

Run the complete, shared CADO-NFS 3.0.0 c120 polynomial search, rank candidate pairs by refined Murphy score, and prepare the top three factor bases using the production 12-bit bound on prime powers. Exclude this common setup and the retrospective audits from the 30-minute collection clock. Report the exclusions and setup costs. Each arm receives one local CPU core for 1,800 seconds of elapsed time, including diagnostic pilots, decision latency, data handling and sieving. Start arms together on three cores and cyclically rotate core assignments at the 10- and 20-minute boundaries between sieve calls. Use native c120 factor and large-prime bounds, cofactorization settings and a common 2,000-wide unit size. Count complete emitted rows up to the deadline, including a partially completed last unit. Preserve disjoint number-field relation spaces.

* **Stock.** Use CADO's highest refined Murphy score, ordinary consecutive algebraic special-q from 600,000, and the production region parameter I=12.
* **Automatic.** Try the three polynomial pairs at I=12 on 24 special-q ideals starting at each of 630,000 and 680,000. Choose the highest measured yield of independent combinations canceling large ideals per native CPU second. Break ties by unique rows per native CPU second, then default. At 6, 15 and 23 minutes compare I=11, 12 and 13 on 16 ideals at each of two new starts, 15,000 and 25,000 beyond the next normal unit. Apply the same selector using the increment relative to the current matrix.
* **Agent.** Use the same pilot design, budgets and options as automatic. Give the model summaries of its own evolving matrix, pilot statistics and prior decisions. It may stay at stock or change the polynomial at initial selection and the region parameter at later checkpoints. Lock each choice before acting on it. While awaiting advice, continue collecting in the current configuration and apply decisions between units. Retain only rows from the field ultimately selected; all same-field pilot coordinates are deduplicated before crediting them. No factors or future outputs enter the advice.

The primary outcome hierarchy is a verified factor, an accepted native singleton purge, then independently usable combinations in a specified submatrix. For this last measure, first deduplicate by (a,b). Restrict to rows with at most two odd large-ideal labels above the two native factor-base bounds, dropping ambiguous large primes at a bad prime of the defining polynomials. Full rows, plus independent graph cycles of one- and two-label rows, give the exact dimension of combinations of this subset canceling every large label. Rational and algebraic labels remain distinct. Smaller prime-ideal parity and square characters are still required for a factor. Record unique rows, primary count, native CPU time and the actual native purge for every arm. If finite matrices are available, run them through square root and verify proper factors. Compare matched times throughout the run and report the automatic arm, even if it does better than the model.

An additional offline audit will include rows with three or more large labels. First contract all one- and two-label equations in the graph, then eliminate the remaining rows over GF(2) in the quotient. This gives the exact dimension of combinations canceling the large-ideal columns on all retained good-prime rows. Independently recompute both norm factorizations at every unique coordinate and run native duplicate removal, renumbering, free relations and singleton purge. Rows with no large ideals count immediately for this metric. A positive count can coexist with an unusable full NFS matrix.

## Implementation and prior work

CADO's production c120 settings use sieve region parameter I=12, rational and algebraic factor-base bounds 2,500,000 and 3,400,000, and large-prime limits of 27 and 28 bits. Changing I affects the lattice region worked for each special-q. Different regions for the same polynomial pair produce compatible rows. Different number fields require separate accounting. Our collection uses one LAS subprocess per 2,000-wide unit on all arms to allow actionable checkpoints; the native c120 preset uses 10,000-wide units. Native partial work at the deadline is retained through its last complete emitted row. The model runs outside the local core and its latency is included in the 30-minute allowance. Native and local CPU are recorded separately.

Singleton removal and combining partial relations are established NFS filtering operations. The experiment tests whether online observations make better use of a fixed collection budget on one public modulus. The online graph statistic counts dimension in the space of selected rows, with only large-ideal parity constraints applied. Randomized small matrices were also checked against direct binary elimination before collection. [Cavallar, Strategies in filtering in the number field sieve](https://ir.cwi.nl/pub/4456) · [CADO-NFS](https://cado-nfs.gitlabpages.inria.fr/)

Boudot and colleagues sampled real special-q work and generated synthetic relation sets to simulate filtering before their RSA-240 computation. Their work establishes a stronger historical baseline for parameter tuning than leaving the sieve settings fixed. The automatic control here tests the narrower question of whether an agent adds value over a cheap pilot-yield rule. [Boudot et al., §§4 and 8](https://arxiv.org/abs/2006.06197)

Run the [collection harness](bench_rsa120_budget.py) in `prepare` and `run` modes against an installed CADO library and a work directory containing its completed c120 polynomial search in `poly/`. The agent branch emits its observations there and accepts a small JSON decision file between units. The [row accounting](rsa120_rows.py), [offline norm and filter checks](audit_rsa120_budget.py) and [comparison script](summarize_rsa120_budget.py) are included.

Two secondary checks were specified during collection. Replay the automatic selector on the agent’s exact observations to distinguish a difference in judgment from a difference in the ranges sampled. Also compare the shared prefix of ordinary, completed 2,000-wide special-q ranges, excluding all pilots. This puts the policies on the same interval of rational primes. Each polynomial can have a different number of prime ideals in that interval, and each width can have a different cost.

To also answer the 30-minute question from a cold start, capture the exact byte lengths of all LAS outputs at 30 minutes after CADO first logged startup. Capture complete emitted lines from in-progress units. This secondary accounting includes the elapsed cost of the shared four-core polynomial search, factor-base creation and orchestration. Each arm uses one core during collection. Audit the captured subsets with the same graph, all-row and native-filter measures. [Capture script](snapshot_rsa120_cutoff.py)
