# Can an agent choose the next quadratic-sieve block at a stall?

## Protocol

The primary comparison is the number of verified proper factors after one intervention at the first eligible stall. The menu consists of five blocks for the polynomials \(x^2-kN\), with \(k\) in 1, 3, 5, 7, 11. The ordinary continuation uses the next block at \(k=1\). Each alternative starts just above \(\sqrt{kN}\). Each block contains 1,536 positive-norm candidates. Every branch inherits all rows and the parity basis at the checkpoint. Each stops at the first verified factor or the block budget.

Use 40 balanced synthetic semiprimes from the existing cohort generator, split equally across 36 and 40 bits and across the two same-residue prime-pair groups modulo four. Use tag `stalled-blocks-heldout-v1`. Starting with \(k=1\), warm up for at least 384 probes. Take the first completed 32-probe segment after reaching that minimum which adds zero usable rows and leaves at least one unmatched large prime. A usable row means a fully base-smooth value or a further partial sharing a prime already seen. Stop the prefix after 1,536 probes. Report pre-stall solves and inputs which never qualify. Development used a separate seed to choose sizes and budgets having a mix of solved and unsolved branches.

Trial-divide by primes up to 199 and accept one remaining prime up to \(199^2\). Include its parity in the common matrix. Reconstruct exact square roots on dependencies and verify both the modular congruence and a proper gcd. Count direct gcd hits separately. Blocks never repeat a previously inspected coordinate for the same multiplier. The small trial-division implementation is a research harness.

Compare ordinary continuation, maximum state-blind ease score, maximum checkpoint-dependent repair score, and a native agent's choices supplied after it sees the blind summaries but before any holdout replay. Ties favor the earliest multiplier. Ease estimates the small-prime log contribution minus log norm size. Repair sums a cofactor-size weight at positions that could match exactly one of the 32 smallest outstanding primes. Also replay every block to measure the upper limit for selection from this menu. Report paired wins and losses and capped probes where failures cost the full block. Record feature and replay times separately. The agent receives a batch of numeric features and may choose an action for each row. It has no access to replay outcomes or factorizations. Save its selections before invoking replay.

If the batch choices are reproducible by a single rule, also run that rule without further model calls on four fresh cohorts tagged `stalled-blocks-replication-v1-{1,2,3,4}` (40 inputs each). Use the same budgets and eligibility. This tests whether the batch judgement can be compiled into the job. Freeze the rule before the first holdout replay. Compare the same baselines and the hindsight limit on these cohorts.

The agent supplied the 24 [locked choices](../raw/smoothenum/stalled_block_blind_choices.json) and a rule. Maximize ease plus 1.5 times the natural logarithm of repair plus a 0.4 bonus for continuing at multiplier 1. The agent chose the coefficients by judgment. Use the same three-decimal input features supplied to the agent. Treat zero repair as a score of negative infinity and use ease plus the continuity bonus if all repairs are zero. Ties favor the smaller multiplier.

## Outcomes

The initial cohort yielded 24 stalls and 16 pre-stall solves. The four further cohorts yielded 96 stalls and 64 pre-stall solves. Every input either qualified or split during the prefix. The selector's frozen formula reproduced all 24 choices the agent submitted from blinded summaries.

| Choice at the stall | Initial factors / 24 | Replication factors / 96 | Replication probes, failures capped | Median replication time per stall |
| --- | ---: | ---: | ---: | ---: |
| Continue with the original polynomial | 16 | 64 | 86,537 | 1.86 ms |
| Choose the block with the best estimated small-prime divisibility and norm size | 17 | 71 | 93,323 | 2.44 ms |
| Choose the block with the most promising unmatched-prime partners | 16 | 66 | 85,646 | 2.20 ms |
| Combine both signals using the agent's rule | 20 | 78 | 85,258 | 2.64 ms |
| Choose the earliest successful block in hindsight | 22 | 86 | 66,198 | — |

On the further cohorts the rule gained 21 splits and lost 7 relative to continuing. Against the size and small-prime rule it gained 8 and lost 1. All 78 splits under the agent rule came from verified square congruences. Two of the 64 continuation successes came from a direct gcd. The pure repair rule stayed with multiplier 1 at 94 of 96 stalls. This is consistent with the way the checkpoint is generated. Every unmatched prime had previously divided a value at multiplier 1.

One exploratory control asks how much the *input's own* unmatched primes contributed. We kept each input's ease scores and substituted another stalled input's repair scores, averaging over all other replication inputs with the same bit length and prime residue group. This gave an expected 75.04 splits, compared with 78 using the correct checkpoint. The control shows that generic multiplier preferences can reproduce much of the observed gain. The comparison needs fresh data for a quantitative estimate of the benefit from matching the backlog.

The timing charges the chosen block through its first split or cutoff and the arithmetic for all features used to select it. It excludes checkpoint setup, replay cloning, sorting the backlog, and the original chat exchange. All replication choices run as ordinary arithmetic without inference. The reported times come from one sequential run of this Python harness. The rule spent 251 ms in the measured operations across the 96 replication stalls, versus 178 ms for continuation. It improved the probability of splitting at a fixed candidate cap, while the measured median time per stalled input increased. An equal-wall-time trial in an optimized implementation would be needed to establish practical factoring speed. These results concern a one-block intervention on small synthetic inputs and supply no asymptotic improvement.

Combining partial relations with a common large prime is classical. Knuth–Schroeppel multiplier selection already uses estimates of divisibility by small primes. The experimental question concerns combining this information with the actual outstanding partials at a stall. Using language models to propose reusable rules with an exact evaluator also has precedent. [Pomerance, The Quadratic Sieve Factoring Algorithm](https://math.dartmouth.edu/~carlp/PDF/paper52.pdf) · [FLINT multiplier selection](https://flintlib.org/doc/qsieve/qsieve_knuth_schroeppel.html) · [Romera-Paredes et al., FunSearch](https://www.nature.com/articles/s41586-023-06924-6)

## Reproduction

The [raw replays](../raw/smoothenum/stalled_block_replays.jsonl) contain all 200 inputs, numerical features, per-block work, and factor certificates. The [summarizer](summarize_stalled_blocks.py) checks every certificate and reproduces the paired counts and the exploratory control using the Python standard library. To regenerate the replay data, install gmpy2, python-flint and SymPy, then run the [replay script](replay_stalled_blocks.py) with mode `replay` and each of the five cohort tags. Mode `blind` emits the same features without looking at block outcomes.
