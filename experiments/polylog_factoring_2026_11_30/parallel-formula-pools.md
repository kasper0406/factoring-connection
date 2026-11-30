# Choosing a second polynomial while the ordinary sieve continues

The earlier [block selection experiment](stalled-block-selection.md) picked one block at a stall. In its 96 replication stalls, the union of independently successful ordinary and alternative blocks reached 84 splits for the small-prime and size selector and 85 for the agent selector. This comparison reserves the ordinary block for the primary worker and ranks the four remaining multipliers for the second one. The sets differ on just one input. Each branch used only its own relations after the fork.

## Prospective shared-matrix test

Use 192 fresh inputs from cohort tag `stalled-shared-formula-v1`, with 24 per subgroup at each of 36, 40, 44, and 48 bits. Use the existing first-stall rule, bounds, block width, checkpoint state, and agent coefficients. Every paired run gets the same cap of 3,072 new candidate evaluations. The primary stream evaluates the next 1,536 ordinary candidates. The secondary stream evaluates an alternate polynomial at multiplier 3, 5, 7, or 11. Alternate primary and secondary candidates in a single shared relation matrix until the first verified factor. For a same-polynomial control, split the next 3,072 consecutive ordinary candidates into even and odd offsets and interleave them. That control encounters exactly the original candidate order.

Choose the secondary multiplier by estimated small-prime divisibility and norm size, or by the agent's frozen combined score, restricted to the four alternatives. In this comparison the continuation bonus in the score never applies. Compare verified factors at the common cap and paired wins and losses. Replay all four alternative joint blocks to bound the opportunity for multiplier selection in hindsight. Also replay the two streams separately from the same checkpoint to measure how often pooling gives a factor neither single block finds alone. Report both the full cohort and the old 36/40-bit range. This is a deterministic simulation of two relation streams with immediate sharing, no model latency, and no claim about wall-clock scaling.

## Results

Forty-seven inputs split during the common prefix. All 145 remaining inputs reached an eligible stall. All 192 inputs were distinct from the previous experiment's 200 inputs. For each stalled input, the experiment verified every reported proper divisor and every saved square congruence.

| Input size | Stalls | Ordinary only, double work allowance | Ordinary + simple alternative | Ordinary + agent-selected alternative | Best alternative in hindsight |
| --- | ---: | ---: | ---: | ---: | ---: |
| 36 bits | 17 | 15 | 17 | 17 | 17 |
| 40 bits | 37 | 29 | 34 | 35 | 35 |
| 44 bits | 46 | 21 | 14 | 14 | 15 |
| 48 bits | 45 | 9 | 5 | 5 | 5 |
| All | 145 | 74 | 70 | 71 | 72 |

Thirteen of the 71 agent-selected successes required pooling. Neither stream split those 13 inputs when replayed separately from the same starting matrix and limited to the same 1,536 candidates per stream. The simple selector also had 13 such successes. Of the 36 stalls where the two selectors chose different multipliers, one choice changed whether a factor was found by the cap.

The agent-selected pair gained nine splits and lost twelve relative to putting both streams on ordinary work. Even a perfect choice among all four alternatives yields only one additional split over the agent. Allowing the second stream to continue ordinary work as a fifth action raises the hindsight ceiling to 83. Nine inputs split only with some alternative and eleven split only with the longer ordinary continuation. This leaves more room for deciding *whether* to change formulas than for ranking the four alternatives in this particular setup.

The 36/40-bit pattern reversed at 44/48 bits under the same small factor base and probe budget. Those fixed parameters were chosen for the previous small-input pilot. The results establish neither a scaling law nor the timing of a live model call. A routine operating in the background only affects a job once its proposed formula is ready and has produced useful relations. Offline formula discovery can amortize the search across inputs. Tests of per-input generation should charge the time and compute taken by the generator and the opportunity cost of the second worker.

Related work includes Coppersmith's multiple-number-field variant and the recent fan construction. Both use families of carefully related polynomials. Their heuristic analyses illustrate how multiple polynomials can affect the constant in the exponent of the number field sieve. Our experiment used the quadratic sieve and tested a fixed menu of multipliers. [The development of the number field sieve, chapters 2 and 3](https://www.cs.umd.edu/~gasarch/TOPICS/factoring/1993_Book_TheDevelopmentOfTheNumberField.pdf) · [Fan Factories](https://storage.googleapis.com/deepmind-media/papers/Fan_Factories_Multiple_Number_Fields_in_Factorization_Factories_and_Batch_NFS.pdf)

The [raw outcomes](../raw/smoothenum/parallel_formula_pools.jsonl) and the [replay and certificate checker](replay_parallel_formulas.py) reproduce the counts. Run the script with no arguments to regenerate the JSON lines, or with `--summarize experiments/raw/smoothenum/parallel_formula_pools.jsonl` to verify the saved certificates and print counts by input size.
