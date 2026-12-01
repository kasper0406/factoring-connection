# Paired time to first verified factor

Freeze this design before running the holdout. Use the default holdout seed, indices 0–11 at each of 84 and 96 bits, two repetitions, all four arms, one pinned logical CPU, a fresh working directory per arm. The two development inputs use a separate seed. Only the integer enters the timed solver.

- Ordinary ordering tests every new dependency as it appears.
- Targeting gives priority to algebraic special primes whose columns occur just once and whose row has few other singleton columns. It tests each new dependency as it appears. The primary comparison is ordinary time divided by targeting time.
- Surplus follows ordinary order and waits for eight dependencies, then tries them in discovery order.
- Shortest follows the same collection rule as surplus and tries the eight dependencies in order of increasing number of constituent rows. These two comparisons are exploratory.

Use wall time from the input through polynomial construction, factor base, relation collection, matrix updates and square roots to the first verified proper divisor. The sieve finishes its current batch of 16 lattices before its rows become available. The matrix then consumes rows one at a time. The upper budget is 160 batches or exhaustion of eligible ideals. Publish all runs, including failures. Successful comparisons average the two repetitions separately for each input and arm before computing paired ratios. Report failures separately if present. Give the median paired ratio, the win count and the geometric mean with a 95% paired input bootstrap interval, resampling within each bit size. The input is the replication unit. Intervals are pointwise. This is a test of a small cubic NFS prototype.

Frozen benchmark SHA-256 is `eeb940878b34901b0aa5ce0628afa239a90637abd2795f488eec657bd5fddbe4`.
