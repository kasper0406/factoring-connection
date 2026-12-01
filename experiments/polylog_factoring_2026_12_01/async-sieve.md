# An asynchronous advisor beside the ordinary sieve

An ordinary worker can run continuously while an advisor reads completed relations and a helper tests proposals. Until a proposal is ready, the helper can process its own disjoint ordinary ranges. This architecture separates two quantities, how much the helper adds to the main worker and what the same helper could add by doing ordinary work throughout. CADO's clients already support distributed relation collection through work units. [CADO-NFS](https://github.com/cado-nfs/cado-nfs)

## Marginal yield with inference fully overlapped

Replay the four 100-digit inputs from the [live target-search experiment](live-relation-search.md). Keep the first-round ordinary stream in every configuration. Add either that round's sealed model-directed stream or the next 75-second ordinary stream on the same polynomial. The latter covers a disjoint, neighboring special-q interval. Recompute the rank of each union from the original first-round seed on each input, deduplicating by coordinate. Each worker contributes 75 seconds of native collection per input. The streams were originally collected separately. This isolates useful arithmetic work and omits inference latency and hardware contention. [Replay code](replay_side_worker.py) · [Audited counts and CPU times](../raw/smoothenum/side_worker_replay.json)

| Input | Ordinary worker | Ordinary plus guided worker | Two ordinary workers |
|---|---:|---:|---:|
| c100-1 | 445 | 729 | 900 |
| c100-2 | 441 | 674 | 860 |
| c100-3 | 408 | 666 | 862 |
| c100-4 | 515 | 802 | 1,067 |
| Total new independent large-ideal combinations | 1,809 | 2,871 | 3,689 |

The model-directed worker added 1,062 combinations after the ordinary stream had been incorporated. It generated 1,051 in isolation. Interactions between batches contributed 11 extra. The second ordinary worker added 1,880 after incorporating the main stream. Including relations with three or more large ideals gives totals of 1,809, 2,872 and 3,689 respectively. These counts measure partial progress toward a matrix for factoring.

## Live controller

The [demonstrator](async_sieve_demo.py) uses one process per sieve worker and a separate process to snapshot completed batch files. The two workers take disjoint interleaved ordinary intervals. The helper accepts an atomically published plan at its next batch boundary, works through the requested ideals and returns to ordinary work when the queue is empty. The advisor receives a fresh graph for its second decision while the main worker continues. The [auditor](audit_async_sieve.py) verifies both integer norms, accumulates the graph on the deduplicated union, and intersects the native execution intervals with the observed decision windows. This tests scheduling on CPU sieve workers with a separately hosted model. It does not benchmark GPU inference or GPU sieving.

On c100-1, two live advice windows lasted 42.55 and 46.61 seconds. Together they spanned 89.16 seconds. The ordinary worker was in native LAS for 89.15 of those seconds, and so was the helper, to two decimals. The first reply commissioned 80 grounded algebraic and 64 grounded rational ideals. At the second snapshot the completed algebraic probe had contributed 28 combinations in 5.33 native CPU seconds against the ordinary background at that snapshot. The advisor returned the helper to ordinary work. The rational probe had already been dispatched when the second snapshot was taken; its result was unavailable to that decision. Both probes together added 43 combinations after accounting for all ordinary rows in the completed run and used 9.14 native CPU seconds. With the 325 seed combinations subtracted, the main worker alone contributed 909, the main worker plus the helper's ordinary batches contributed 1,701, and including both probes raised the result to 1,744. These three live numbers share the same recorded batches. The four-input replay above supplies the equal-compute comparison. [Verified live timings, snapshots and decisions](../raw/smoothenum/async_sieve_live.json)

The completed demonstration lasted 133.6 seconds through the ordinary worker's final batch. It started the two disjoint ordinary ranges at 555,000 and 557,000. A first attempt reached its four-minute guard while waiting for the first handoff; both workers kept collecting ordinary rows. A second attempt executed the first proposal and stopped when building the next snapshot due to a path-handling error. The path handling was fixed and tested on the preserved rows before the complete rerun. Neither preliminary attempt contributes rows or timings to the completed demonstration.
