# One-sided near misses in CADO-NFS

Use a native CADO 3.0.0 lattice sieve. The development cohort consists of one fresh balanced semiprime at each of 100, 110 and 118 bits. Reuse the previous small cubic benchmark's factor bases, batch widths, polynomial constructor, native matrix and square-root pipeline. Its base prime limit is 6,000, its large-prime bound is 15 bits and its ordinary post-sieve cofactor cap is 22 bits. Keep the rational side fixed. Widen the algebraic cap to 28 bits and dump native survivors before final cofactorization. Retain a residual above the ordinary cap and at most the widened cap if the rational residual is one or a verified admissible prime. Label every in-band residual by exact factorization. For each success, verify both full norms, serialize their prime factors and add the relation to its native sieve interval. Compare the first accepted native purge at the same interval boundaries, and verify a factor from each accepted matrix. The replay charges zero for recognizing or reconstructing the extra rows. Its elapsed time is not a speed estimate.

## Frozen timing comparison

All three development inputs reached an accepted matrix one interval earlier under the augmented replay. Freeze the following policies before testing fresh inputs from the disjoint tag near-miss-replication-v1.

- Ordinary uses the published small benchmark's parameters.
- Size control raises only the algebraic cap to 27 bits. Among composite residuals with all prime factors above 6,000, every residual below 6,000 times 32,768 has only admissible factors. A 27-bit cap fits inside that interval.
- Wide control admits up to 28 bits and uses CADO's automatically widened approximate logarithmic sieve screen.
- The LLM proposal admits up to 28 bits after trial division while holding both approximate log screens at the ordinary setting, 22/15 + 0.3. This tests whether a generous final check can recover information already paid for in the sieve. This uses existing CADO parameters. There are no inference calls in the timed worker.

Run all four policies at 100, 110 and 118 bits, three new moduli per size. Shuffle the policy order on each input, pin the process and all children to one CPU, and charge setup, every collection batch, failed filter probes, filtering, linear algebra, and square root through the first verified factor. Report every input including losses. Use median paired time ratios. The fixed batch size and per-batch process startup are part of this small benchmark.

## Production-parameter check

On the first four existing 100-digit inputs, use polynomial A and the existing seed relations. Check a new fixed interval 700000 <= q < 701000. Compare ordinary LAS with an exported survivor census that keeps the rational settings fixed, lifts the algebraic exact cap from 51 to 54 bits and the algebraic approximate sieve threshold from 1.93 to 2.15. Keep the original rational finishing condition (one or a known admissible prime). Also count complete relations when the rational residual itself requires factoring. Verify novel full rows and the added large-ideal cancellations after combining with ordinary rows and the existing seed. These four inputs are a prescribed-interval yield check, separate from the fresh end-to-end holdout.

## Follow-up comparisons

After the first timing results, repeat all nine paired inputs with one persistent, single-threaded LAS worker per policy. Request synchronous output at each special prime, check each relation's congruence, pause the worker while testing each matrix checkpoint, and measure wall time through a verified split. Match the original total relation count and stopping prefix for every arm.

On the 100-digit inputs also exchange the two sieve sides. Open the rational exact cap from 48 to 52 bits and its approximate threshold from 1.90 to 2.15, keeping the algebraic settings at their ordinary values. Test both sets of recovered rows together on the larger existing ordinary archive. This is an exploratory mirror of the original algebraic census.

As a separate test of the LLM's per-candidate advice, use two new inputs at each small bit length from the tag near-miss-rank-v1. Before seeing these outcomes, fix the quota at the same top quarter of each batch (rounded up) for both rules. One rule orders candidates by the size of the unfinished algebraic cofactor. The LLM rule first prefers a rational side with zero remaining cofactor primes, then uses the same size ordering. These features are available before final cofactorization. Replay the selected exact rows against ordinary collection and compare the first verified matrix prefix. These replays measure selection quality and do not time a deployed classifier.
