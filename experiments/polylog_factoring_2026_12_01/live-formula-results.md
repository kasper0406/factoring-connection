# Does live formula selection help a stalled factoring run?

Switching from the ordinary quadratic relation stream to continued fractions helped on these small semiprimes. A simple rule that picked one continued-fraction multiplier per input and kept it was stronger than the live controller. The controller could retire the ordinary formula, publish a new multiplier from a live snapshot, revive old generators and preserve their rows. No external model credits were used. [Protocol](live-formula-protocol.md)

## Fresh stalled inputs

The campaign began with 112 development moduli and 91 eligible stalls. The advisor made six successive decisions after inspecting each completed batch. It first tried targeting a missing large prime on inputs with a populated backlog. When some inputs produced many dependencies without a proper divisor, it introduced a generator that chooses a multiplier using small-prime divisibility. Later it retired low-yield targeted streams and revived them on selected inputs. The auditor reproduces every development dashboard hash from the common precursor and the previously published instructions. [Recorded decisions](../raw/smoothenum/live_formula_decisions.jsonl) · [Frozen plan](live-formula-plan.json)

Of 224 fresh moduli from 36 through 72 bits, 33 split during the common prefix, 182 stalled and nine reached the prefix cap without triggering the stall condition. Each entry below counts verified factors from the same 182 stalls. Each policy received the entire worker budget and could stop on its first factor.

| Worker policy | 3,072 candidates per stall | 12 ms of one CPU per stall |
| --- | ---: | ---: |
| Ordinary quadratic continuation | 48 | 50 |
| Earlier size-based switch | 53 | 52 |
| Unmultiplied continued fractions | 140 | 137 |
| Target an outstanding prime, with plain CF fallback | 130 | 125 |
| Pick one continued-fraction multiplier for each modulus and keep it | **153** | **144** |
| Change to another scored multiplier each batch | 125 | 118 |
| Use only bit length and stage, ignoring the current matrix | 137 | 133 |
| Apply the six frozen LLM decisions to the current matrix | 137 | 130 |

At the candidate cap the matrix-aware and matrix-blind schedules each won one input over the other. The fixed per-input multiplier solved all 137 of the controller's successes and sixteen more. The controller switched actions on 133 inputs and returned to a previously paused action on 69. Re-eliminating the exact recorded rows without the targeted generator removed the observed verified split on 72 inputs. Those targeted rows participated in real work, but spending the same candidate budget on the fixed generator still yielded the better outcome. The ablation does not model the replacement rows a different policy would have generated. Small CPU differences around a deadline can vary by run. [Paired records](../raw/smoothenum/live_formula_holdout.jsonl.gz)

## Feedback while arithmetic kept running

A single arithmetic worker rotated through inputs while the advisor read snapshots and published rule revisions. Each input kept its matrix and each generator's position. The ordinary control, the fixed multiplier control, and the first published backlog rule used the same inputs and per-case CPU limit. Controls ran separately. Times below include worker-side polling and selection. The external LLM ran concurrently and its compute was unmetered.

| Worker policy | 24 eligible stalls, 80–96 bits, 3 s CPU per case | 36 fresh moduli, 88–104 bits, 4 s CPU per case |
| --- | ---: | ---: |
| Ordinary throughout | 0 | 0 |
| Fixed preferred multiplier | **23** | **23** |
| First backlog rule available from the start | **23** | 21 |
| Live revisions with ordinary work until the first reply | **23** | 18 |

On the first cohort, the worker processed 4,444,928 candidates before consuming the first model decision. It finished while the model was preparing a second decision. It matched the fixed multiplier's 23 factors, taking 35.9 worker CPU seconds across the cohort against 20.3 for that control.

On the fresh harder cohort the worker applied four live updates at 12.7, 24.9, 55.3 and 71.4 seconds. It replaced ordinary work with small-norm generation, activated targeted repair as the backlog grew, and then tried a continued fraction of the square root of twice the input on stalled matrices. The even multiplier was outside the original twelve odd choices. Its stream processed 716,544 candidate equations. The last update retired that stream and let previously used generators resume. The launcher's supported equation families remained fixed; this trial tested new instances of a compatible formula and live changes in allocation. The clock never paused for advice. The final live run used 105.1 worker CPU seconds versus 85.4 for the fixed multiplier. Differences in total CPU reflect early verified factors and the common per-input timeout. [Revisions, snapshots, elapsed work and factor certificates](../raw/smoothenum/live_formula_async.json.gz)

## Can a strong incumbent benefit from a late replacement?

A third fresh cohort contained 172 eligible stalls among 192 moduli at 56, 64 and 72 bits. Every arm started from the same preferred generator, giving it 2,304 candidates or 9 ms. The feedback rule chose the last quarter using accumulated dependencies and the unmatched-prime count. At 3,072 candidates per input, continuing the incumbent solved 113, always switching to a different scored multiplier solved 98, forcing outstanding primes solved 98, trying the even multiplier solved 97 and the feedback rule solved 99. The union of the four continuation choices still solved only 113: even perfect hindsight could not add a single split at that checkpoint on those inputs. In the separate CPU-limited trial the incumbent solved 81 and feedback solved 74, with two gains and nine losses. The hindsight result concerns the exact candidate-budget branches only. [Late-switch records](../raw/smoothenum/live_formula_late.jsonl.gz)

## Arithmetic and prior work

All generators emit an explicitly checkable congruence of the form $x^2\equiv v\pmod N$. The ordinary stream tests $x^2-kN$ near a square root. Continued fractions of $\sqrt{kN}$ supply smaller signed residues $x^2-kNy^2$. Choosing the multiplier from a fixed small menu costs time once, and the worker charges that cost. The scored control estimates small-prime contributions with a size penalty. Morrison and Brillhart developed continued-fraction factoring; small-prime multiplier scoring and online operator selection also have substantial prior literature. The project's earlier equation comparison already included plain and multiple CF streams. [Morrison and Brillhart](https://doi.org/10.1090/S0025-5718-1975-0371800-5) · [FLINT's multiplier selection](https://flintlib.org/doc/algorithms/number-theory/quadratic-sieve.html) · [DaCosta et al. on dynamic operator selection](https://www.cs.ubc.ca/~hutter/EARG.shtml/earg/papers08/pap333s1-dacosta.pdf) · [Earlier project comparison](../polylog_factoring_2026_11_30/equation-pair-results.md)

For the targeted generator, pick an unmatched prime $q$ and a public root $r^2\equiv N\pmod q$. If $u/v$ is a convergent of $(\sqrt{N}-r)/q$, set $x=qu+rv$. Then $x^2-Nv^2$ is divisible by $q$. The signed residual is $\pm qD$ for the next complete denominator $D$, allowing cheap evaluation. A row can close the missing prime when the remaining cofactor is admissible. Both the sign and all odd prime valuations enter the common binary matrix. The auditor checks the recurrence against its congruence, verifies every reported divisor, and checks that the different test cohorts are disjoint. This is a one-large-prime toy harness with equal-length input factors and fixed prime base, and every comparison starts after a shared prefix. The results supply no speed claim for production NFS or for the asymptotic exponent.

## Reproduction

Use Python with python-flint and gmpy2. Run from this directory. The first command audits the archived outcomes without repeating machine-dependent timings. For an asynchronous trial, start one worker in a fresh directory, inspect its dashboard, and publish decisions in another terminal. For each control, substitute its name for live and use the same cohort option.

~~~sh
python audit_live_formulas.py
python live_formula_controller.py holdout --plan live-formula-plan.json --output holdout.jsonl
python late_formula_switch.py late.jsonl
python live_formula_async.py /tmp/factoring-live-example live --replication
python live_formula_async.py /tmp/factoring-live-example publish --rules '[{"when":{"open_min":10},"use":"target"},{"use":"best"}]' --reason 'Try an existing unmatched prime when the backlog has grown.'
~~~
