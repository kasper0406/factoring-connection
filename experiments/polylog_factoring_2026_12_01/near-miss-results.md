# Can the sieve reuse a candidate when one side is already factored?

The tested cofactor bands supplied 680 distinct extra relations on four 100-digit inputs. Adding them together to the existing ordinary relation pools produced zero new independent cancellations of large prime ideals. On much smaller inputs the extra relations could move a native matrix checkpoint earlier. All three deployable rescue policies took longer than ordinary collection to produce a verified factor on every timed input. [Frozen design and follow-up comparisons](near-miss-protocol.md)

## What the development examples showed

At 100, 110 and 118 **bits**, the first ordinary matrix passed CADO's purge after 3, 5 and 8 intervals. Giving the same sieve all of the verified algebraic near misses in the chosen band moved those checkpoints to 2, 4 and 7 intervals. All six matrices yielded proper divisors. Of 5,039 in-band native survivor records, 4,781 met the full relation requirements. Deduplication against previously available coordinates and same-batch ordinary rows left 4,176 additions over the original intervals. These rates apply after CADO's approximate sieve, trial division and preliminary leftover checks. A second census reproduced all three label hashes, all interval counts and all six stopping prefixes. [Development census](../raw/smoothenum/near_miss_census.jsonl)

The examples suggested a cheap rule. CADO first uses an approximate log score, then checks the actual remaining cofactor after trial division. A generous final check might rescue useful work while preserving the original cost of the approximate sieve. The model selected a 28-bit final cap and kept the original approximate screens. The size-only control used 27 bits. If every remaining prime exceeds 6,000, a **composite** cofactor below 6,000 times 32,768 cannot contain a prime above the allowed 32,768 bound. This explains why the 26- and 27-bit records in the development sample were easy to recognize. A second control widened both stages. The controls and the model rule use existing CADO parameters and run without live inference. CADO's source describes the default threshold as an empirical tuning choice. Earlier work measured alternative sieve-stage strategies on RSA-250 data. [CADO log-screen calculation](https://github.com/cado-nfs/cado-nfs/blob/692ecb7e62f0f3bdab88ee44cc60b8ded0ea1a1b/sieve/las-norms.cpp) · [Bouillaguet, Fleury, Fouque and Kirchner](https://eprint.iacr.org/2023/801)

## Can the LLM select better candidates at the same quota?

On six further fresh inputs we compared two rules that could each finish only the top quarter of the candidates per interval. Checking the smallest unfinished cofactor first produced 2,095 extra coordinates from 2,716 selections. Giving first priority to candidates whose other side had no leftover primes, then sorting by cofactor size, produced **2,289** from the same 2,716 selections, a **9.3% gain**. It yielded more fresh rows on all six inputs. We measured these counts through the full ordinary interval budget of each input.

The two rules reached the same first verified matrix checkpoint on **all six inputs**. Across the six they needed 37 intervals each, ordinary needed 39, and admitting all verified near misses with free recognition needed 30. The model's extra 194 rows did not advance any checkpoint beyond the size-only rule at this resolution. All 24 replayed or ordinary matrices yielded a proper divisor. [Matched candidate quotas and square-root results](../raw/smoothenum/near_miss_ranked.jsonl)

## Time through a verified factor on nine fresh inputs

The three moduli at each of 100, 110 and 118 bits were disjoint from development. Each row below sums the collection intervals across all nine moduli. The last two columns are medians of paired elapsed-time ratios, with ordinary collection on the same input as the denominator. A ratio above one means slower.

| Policy | Total intervals | Inputs needing fewer intervals | Restart LAS at each checkpoint | Keep one LAS worker running |
| --- | ---: | ---: | ---: | ---: |
| Ordinary | 74 | — | 1.000 | 1.000 |
| Size-only control | 65 | 7/9 | 3.769 | 1.418 |
| Widen both stages | 58 | 8/9 | 3.280 | 1.404 |
| LLM rule, widen only the final check | 70 | 3/9 | 4.047 | 1.348 |

The persistent worker removed most of the restart penalty. It used one CPU, paused for filter checks and reproduced the same raw row counts and stopping intervals in all 36 configurations. Both implementations verified a divisor on all nine inputs for all four policies, giving 72 timed splits. Each configuration was timed once per implementation. These are the project's small cubic settings. One-time cofactor strategy setup, the width of the checkpoints and machine load all affect the timing ratios. [Paired timing records](../raw/smoothenum/near_miss_timings.jsonl) · [Persistent worker](near_miss_stream.py)

## What happened on four 100-digit semiprimes

We tested both orientations in a fixed new interval of the same four CADO polynomials used in the earlier target-search experiment. The original algebraic-band census yielded 116 distinct new rows when the rational side already had at most one admissible prime left. The mirror added 186 under the opposite condition. As an optimistic extension, we also fully factored the other residual when it was composite. This contributed another 378 coordinates. We checked both complete norm factorizations for every addition.

| Input | Algebraic misses rescued | Rational misses rescued | Ordinary archived rows inspected, before deduplication | New independent large-ideal cancellations from both bands |
| --- | ---: | ---: | ---: | ---: |
| c100-1 | 71 | 127 | 691,354 | 0 |
| c100-2 | 35 | 105 | 663,855 | 0 |
| c100-3 | 38 | 122 | 626,256 | 0 |
| c100-4 | 46 | 136 | 725,075 | 0 |

There is an arithmetic explanation for the scarcity of partners. The ordinary algebraic cap was 51 bits and each allowed prime was below $2^{26}$. The dump had no in-band residual with a prime divisor below the algebraic base limit of 800,000. Three such primes would already exceed the widened 54-bit cap. Consequently every successful residual in this band had exactly two primes, **both above $2^{25}$**. On the rational side the corresponding lower bound was $2^{23}$. We verified the residual factorizations in both orientations. These prime size restrictions put a concrete condition on what another row must supply.

Starting from all 680 new rows together, iterative removal of rows with an unmatched odd column eliminated 679. An exact binary-rank comparison gave zero added cancellations for the remaining case as well. CADO's native purge still requested more relations on all four inputs before and after adding the new rows. This measures these particular bands and archives, which were all short of a complete matrix. A larger or later relation pool can have other partners. [Algebraic census and row certificates](../raw/smoothenum/near_miss_c100.jsonl) · [Rational census, combined rank and native filter](../raw/smoothenum/near_miss_mirror.jsonl)

## Reproduction

The small runs require CADO 3.0.0, python-flint and gmpy2. Give the scripts the absolute path to CADO's library directory and make its shared libraries available. The 100-digit run additionally uses CADO's Python dependencies and the archived A polynomials, factor bases, ordinary files and seeds from the [one-shot pilot](../polylog_factoring_2026_11_30/one-shot-polynomial-pilot.md) and [live target search](live-relation-search.md). The result files include the exact 100-digit polynomials and all 680 added rows for an independent check without those archives. The native archive comparison requires the actual ordinary streams.

~~~sh
python near_miss.py "$cado_lib" census --bits 100 110 118
python near_miss.py "$cado_lib" timed --cohort near-miss-replication-v1 --instances 3
python near_miss_stream.py "$cado_lib"
python near_miss.py "$cado_lib" ranked --cohort near-miss-rank-v1 --instances 2
python near_miss_c100.py "$cado_lib" "$pilot_dir" "$seed_dir" > algebraic.jsonl
python near_miss_c100.py "$cado_lib" "$pilot_dir" "$seed_dir" --mirror-of algebraic.jsonl
python audit_near_miss.py
~~~
