# Tightening the November 29 two-timer factoring bound

**Finding, November 30, 2026.** Sulmone and Astra's release 3.1.0 reports $L_N[1/3,1.9431417]$ expected bit operations on a fixed classical multitape machine for complete factorization of every binary input. This is already below our November 29 KeyBreak-based $2.80546$. Even their earlier round with constant $7/3$ precedes their elliptic screening improvement and gives a smaller coefficient. Their paper credits Kasper Nielsen's factoring-connection manuscripts and the KeyBreak descent. Standard GNFS has heuristic coefficient $(64/9)^{1/3}\simeq1.923$, and Coppersmith's many-field variant has heuristic coefficient about $1.902$. [Sulmone and Astra, abstract and §§1, 25 and 28](https://github.com/sulmone/ai-research/blob/12a530d8c7af26aeb7a58b1ae88704defeadf433/rigorous-factoring/paper-t3/paper.pdf) · [Public comparison and review status](https://bigospeedrun.com/integer-factoring-randomized) · [KeyBreak](https://crypto.sjtu.edu.cn/factoring.pdf) · [Our previous calculation](../polylog_factoring_2026_11_29/expected-shape-descent.md)

**Result (proved as an implication of the source's estimates and parameterized construction).** The parameters below give the coefficient **$C=1.94313998$** under the same analytic premises, improving the published round 44 coefficient by exactly **$43/25{,}000{,}000=0.00000172$**. We use the published round 44 theorem as a subroutine. The running-time argument depends on Dirichlet GRH including ordinary RH, the corrected KeyBreak estimates, the source's smooth-order estimate (6) and the Dedekind-zeta zero-free strip it uses for its character tests. The arithmetic has been checked against the two pinned public Python sources. The underlying preprints and this deduction await independent expert verification. Practical speed and a complete factoring implementation are **not yet tested**. [Sulmone and Astra, §§3, 8 and 24.4, Appendix B](https://github.com/sulmone/ai-research/blob/12a530d8c7af26aeb7a58b1ae88704defeadf433/rigorous-factoring/paper-t3/paper.pdf)

## Algorithm and parameters

Use the rectangular private search, the public verification steps and the order of the two coordinate factorizations in supplement §§47–49. When a coordinate has passed its size check, call the **frozen published round 44** algorithm on that residual. The outer wrapper has a different parameter set, and no call from the published procedure enters the new wrapper. Its smaller time coefficient permits shorter timeouts. Rebalance the amounts assigned to the two coordinates and recompute the auxiliary cutoffs. The first harvest is the test for the prescribed smaller primes dividing the first coordinate. The two timeouts are paid only at the stages that reach them. [Frozen supplement, (116)–(119) and §49](https://github.com/sulmone/ai-research/blob/12a530d8c7af26aeb7a58b1ae88704defeadf433/rigorous-factoring/frozen/supplement-r44.tex)

| Parameter | Published round 44 | This witness |
| --- | ---: | ---: |
| Base coefficient $b$ | 0.850580 | 0.850583 |
| Degree coefficient $\kappa$ | 1.00508 | 1.00508 |
| Terminal scale $T$ | 0.737780 | 0.737779 |
| First coordinate's share $s_1$ | 0.435337 | 0.435313 |
| Occupied lower bands on the first side | $1$ through $198236$ | $1$ through $198232$ |
| Occupied lower bands on the second side | $205103$ through $259158$ | $205099$ through $259156$ |
| Inner routine / time coefficient $a$ | round 42 / 1.94326 | round 44 / 1.943143 |
| Auxiliary ideal levels | 38 | 42 |

The grid has $m=2^{18}$ bands, auxiliary cutoff $v=2^{20}$, slope ratio $0.71437$, elliptic upper scalar $0.707107$, slack $\xi=10^{-8}$ and auxiliary rounding denominator $10^{12}$.

**Time and success.** Write $\Lambda=(\log N)^{1/3}(\log\log N)^{2/3}$. Each residual $M$ goes through its own exact size test $M\le N^{\mu_j}$ before its timed call. Let $u_j$ be the upper dyadic approximation to $\mu_j^{1/3}$ as in (119). A slice of $\exp[(a u_j+o(1))\Lambda]$ suffices. The published theorem gives expected time $\exp[(1.9431417+o(1))\mu_j^{1/3}\Lambda]$ uniformly on the admitted large residuals, with bounded cost in expectation on any fixed finite initial range. The checked margin $(a-1.9431417)\min_j u_j>5\cdot10^{-7}$ gives eventual timeout probability at most $1/2$ by Markov's inequality. Repeating on fresh randomness for $n=\operatorname{bit}(N)$ slices gives failure probability at most $2^{-n}$ per call. The failure bound for all calls in an epoch is $2R_s2^{-n}=o(1)$, with $R_s$ the source's subexponential cap on row attempts. Only exact prime factorizations advance the private screen.

The fixed rectangle has complementary shares and scaled area at most $N/16$, so the source's lattice recovery and root-fibre argument apply. For the new band supports the arithmetic verifies the lower bounds on every occupied band's size and mass, and $3P/\kappa-1/z_m>2$ for the total rebate $P$ and terminal exponent $z_m$. The corrected surviving fraction is still at least $11/16-o(1)$, giving the required character bound $5/11+o(1)$. Small-divisor detection, the simultaneous good-field event, the relation quotas and exact square and divisor checks use the same proofs. The added levels are fixed. They enter both the sampled finite root-modulus check and the asymptotic moment allowances, with $43(1+q_s M_c)^{42}$ visits per auxiliary try, polynomial in $n$. This establishes the same positive constant probability of a proper split on large hard inputs. The persistent trial divisor handles other random tapes. Recursion on verified factors and deterministic certification return the full prime factorization.

The multitape construction in Appendix B stores each fixed stage as a tape routine and simulates a fixed earlier algorithm in each timed call. Add the four auxiliary levels and one fixed inner-program layer to that construction. All indices, precision bounds, stack records, retained occurrences and sparse linear-algebra charges use the same formulas with the revised coefficients. The finite number of additional tape routines and the polynomial number of outer factor-tree nodes cost $\exp(o(\Lambda))$. These arguments use the paper's corrected area condition with the parent debit at ideal levels and twice the terminal cutoff at rational entry.

## Check of the costs and the limit of this tweak

With $J=C-b-2\xi$, the auxiliary degree is $4/(3bJ)$. The first auxiliary parent is $250000001933/250000000000$. The 42nd parent first reaches $v$. Each of the 42 auxiliary ideal searches and the single rational entry costs $b+2\xi+J=C$. The exact recurrence and both source tables check all levels. The following entries are rounded for display.

| Next largest operations | Coefficient |
| --- | ---: |
| First lower-band harvest | 1.943139773003 |
| Second lower-band harvest | 1.943139597655 |
| Second residual timer | 1.943139180576 |
| Old-field top recognition | 1.943139078711 |
| Old-field near raw proposals | 1.943138958545 |

A stopping rule for further tuning follows directly from the first auxiliary step. In (28) its initial width is $g(1)=9bJ^2/8$. For the parent on the $10^{-12}$ grid to advance from $1$, we need $2g(1)-(J+3\xi)/b\ge1+10^{-12}$. Thus
$$
 \frac94 b^2J^2-J-b-3\xi-b\,10^{-12}\ \ge\ 0.
$$
For this base and slack, the corresponding minimum $C$ lies between $1.9431399774281$ and $1.9431399774282$. The current witness is less than $2.6\cdot10^{-9}$ above this necessary threshold. Further improvement of that magnitude requires changing another parameter or the recurrence. The preprint's broader exclusion at $1.9431365$ applies to its shared-base two-timer model. Its proposed $1.910535$ calculation still requires an unproved probability of obtaining a proper factor. [Source §§24.4, 26–27](https://github.com/sulmone/ai-research/blob/12a530d8c7af26aeb7a58b1ae88704defeadf433/rigorous-factoring/paper-t3/paper.pdf)

## Reproduce the arithmetic

Run the following commands from the repository root. The checker verifies both SHA-256 content hashes, reproduces the original result as a control, and uses the two source implementations to check the new auxiliary cutoffs and charges. It separately computes the private masses by summing every occupied band and checking both cube-root ceilings by exact cubing. The sample input size $2^{800}+37$ in the source's geometry test is a bit length used to test rounded parameters. It is not a factoring benchmark. [Verifier in this repository](check_two_timer_witness.py)

~~~sh
base=https://raw.githubusercontent.com/sulmone/ai-research/12a530d8c7af26aeb7a58b1ae88704defeadf433/rigorous-factoring/frozen
curl -fsSL "$base/ledger-r44.py" -o /tmp/sulmone-ledger-r44.py
curl -fsSL "$base/check-sol-r44.py" -o /tmp/sulmone-check-sol-r44.py
python3 -IB experiments/polylog_factoring_2026_11_30/check_two_timer_witness.py \
  /tmp/sulmone-ledger-r44.py /tmp/sulmone-check-sol-r44.py
~~~
