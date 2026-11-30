# Can we learn which groups of sieve relations to skip?

We traced which sieve intervals supplied the first successful square on twelve small semiprimes, fixed a rule for skipping low-credit intervals, and then ran the sieve with those intervals omitted on fresh inputs. The first eight inputs gave a small timing gain. On sixteen additional inputs the same rule was slightly slower. Collecting the entire configured range made the matrix lighter but took about four times as long as the first accepted prefix. [Training data](../raw/smoothenum/full_q_support.jsonl) · [First test](../raw/smoothenum/live_q_pruning.jsonl) · [Independent replication](../raw/smoothenum/replicate_q_pruning.jsonl)

## Can the successful groups predict what to skip on another input?

| Prospective collection policy | Faster on first eight | Median change in time | Faster on sixteen new inputs | Median change in time |
| --- | ---: | ---: | ---: | ---: |
| Skip by contribution to successful squares per sieve second | 6/8 | −1.3% | 6/16 | +0.9% |
| Skip by raw relation yield per sieve second | 6/8 | −0.7% | 8/16 | +0.6% |
| Skip one random interval per quartet | 4/8 | −0.3% | 5/16 | +2.4% |

The reference in both samples was ordinary ascending collection through a verified split. All 96 fresh-input runs returned proper factors. Timing changes are medians of paired time ratios. A negative change means faster. The independent replication used exactly the omissions learned before the eight-input test and a fresh random-control seed. Each arm was timed once per input. No timing advantage for the learned policy replicated. It beat ordinary order on 12 of 24 inputs in the two samples combined.

Intervals start at 6,000 and are 250 integers wide. The support rule omitted intervals numbered 4, 7, 11, 16, 18 and 24, while the raw-yield rule omitted 4, 6, 11, 16, 20 and 23. On the replication the support rule collected an average of 10.69 intervals before passing purge, compared with 10.06 in ordinary order. It took 3.240 s per verified split on average, compared with 3.222 s in ordinary order. Compared directly with the raw-yield rule it won eight of sixteen. The full-range training runs plus scanning the successful supports cost 143.8 s in total, excluding auxiliary prefix solves. None of that cost was charged to the displayed fresh-input times. [Validation and paired statistics](summarize_q_pruning.py)

## What happens at the end of the range?

Every training input reached both the first accepted prefix and the end of the configured range. There were 57 prefix solves and all returned proper divisors. The 8× checkpoint was outside the configured range for three inputs. The table reports medians of paired ratios relative to that input's first accepted prefix.

| Ordinary sieve range | Inputs | Raw relations | Sparse matrix nonzeros | Charged time to first factor |
| --- | ---: | ---: | ---: | ---: |
| 2× | 12 | 1.85× | 0.80× | 1.30× |
| 4× | 12 | 3.28× | 0.73× | 1.88× |
| 8× | 9 | 5.92× | 0.68× | 2.88× |
| Entire range (6.69–17.83×) | 12 | 8.52× | 0.67× | 4.03× |

The sparse matrices retained 507–707 columns at the full range under CADO's default filtering choices. The extra sieving *alone* exceeded the baseline's entire remaining cost (deduplication through a verified divisor) between 2.13× and 3.57× its initial number of intervals, depending on the input. From each such checkpoint onward, zero-cost filtering and solving could no longer make further serial collection faster on that measured stream. The result is specific to these inputs and timings.

At the largest prefix, the median successful certificate used 957 nonfree coordinates. Across inputs, the median of selected coordinates divided by raw reports was 1.97%. Raw reports include duplicates. Those coordinates occurred in 93–106 of the 107 intervals. A coordinate available in two intervals need only be collected once. Broad coverage therefore measures where selected rows could be obtained. It does not prove that every supplying interval was necessary. [Full-range measurements and per-interval credits](../raw/smoothenum/full_q_support.jsonl)

## What is safe to prune?

For the current parity matrix, a row can occur in some dependency exactly when it is a sum modulo two of other rows. A column appearing in only one row proves that the corresponding row cannot participate in a dependency of the current pool. This justifies singleton removal. New rows can change that conclusion. Passing the parity test only establishes eligibility. A successful congruence must still pass the square-root and gcd steps.

A known successful certificate gives a stronger retrospective statement. All rows outside it may be omitted if the goal is to reproduce that single certificate. This says little about how cheaply those same rows could have been identified in advance. For example, parity rows with odd primes {p}, {q} and {p,q} cancel together, even though no pair cancels. A marginal score can miss exactly such combinations.

There is also a direct group ablation available on a pilot matrix. Zero-extend rows to a common column set. With m rows, parity nullity is m minus rank. Deleting a group of g rows therefore destroys exactly g − (rank before − rank after) independent parity dependencies. This quantifies the loss across the entire parity space. It does not predict which surviving combinations give a proper gcd, and individually harmless deletions need to be re-evaluated when made jointly. This score was not used to train the reported policies.

## What was measured

The twelve training inputs were the six 110-bit and six 118-bit semiprimes from the preceding nested-range study. The initial eight test semiprimes and the sixteen replication semiprimes came from two separate deterministic seeds. The solver received only the number. All comparisons used the same cubic construction, CADO-NFS 3.0.0, one pinned logical CPU and a fixed block Wiedemann seed. The stopwatch charged sieving, the earlier unsuccessful filter probes, deduplication and filtering, sparse linear algebra, characters and square roots through the first verified divisor. Timing was recorded once per input and policy. This is a small-input study. [Previous benchmark](native-surplus-results.md) · [Design fixed before testing](prospective-pruning-design.md)

For training we swept ordinary algebraic special primes from 6,000 inclusive to 32,768 exclusive. We kept the large-prime bound, sieve rectangle and prime side fixed. The 107th interval includes the final short tail. The sweep covers the ordinary special-prime range available under these settings. It does not cover all possible sieve polynomials, coordinates, or candidate divisors of the input. We reused the common collected prefix and charged its measured cost to each stopping policy.

For each training input the native square-root stage produced the list of coordinates in its first successful square. We matched every sieved coordinate to its contributing interval or intervals, splitting credit evenly for duplicate suppliers and excluding free rows from the credit. This measures participation in a specific successful certificate. Many other certificates may work, and credits shared by nearby intervals are correlated. Discarding an interval changes which dependencies the solver sees.

For the prospective test we compared intervals of similar prime size. In each consecutive group of four intervals among the first 24, we omitted the lowest-scoring one. The support score was the total participation credit per measured sieve second across the twelve training inputs. We used two controls with the same omission budget, one based on raw relation yield per second and the other choosing one random omission per quartet. Ordinary order was the reference. We initiated a fresh run for each test policy, before knowing the useful dependencies, so skipped intervals cost no sieving time. The remaining intervals stayed in increasing order. All policies could continue past interval 24. Training time is listed separately. The test concerns a static score across inputs. In particular, it does not evaluate a policy that adapts to the outstanding columns of the current matrix. [Experiment code](bench_support_pruning.py)

## Earlier work

Oversieving and then filtering for a cheaper matrix are established. The RSA-768 authors describe spending about twice the sieving strictly required. Cavallar examined filtering strategies used in three record factorizations. Ekkelkamp studied the prospective problem of estimating how many relations to collect using small sieve samples and the matching of large primes. These sources establish the broader techniques. We did not find a report in them of ranking prime intervals by their contribution to completed square-root certificates and then skipping the lowest-scoring intervals on unseen inputs. [Kleinjung et al.](https://www.iacr.org/archive/crypto2010/62230332/62230332.pdf) · [Cavallar](https://ir.cwi.nl/pub/4456) · [Ekkelkamp](https://ir.cwi.nl/pub/16869)

## Reproduce

Use the CADO-NFS installation and Python environment described in the [native surplus study](native-surplus-results.md). The first call generates the training data. The second learns the omissions from that file and evaluates the locked rules on fresh inputs. The third call repeats the comparison with the identical training file and sixteen additional semiprimes. The summary validates proper divisors, stage totals, disjoint input sets, attribution totals and that the skipped intervals were never collected on each test input.

~~~sh
folder=experiments/polylog_factoring_2026_11_30
cado=/usr/local/lib/cado-nfs-3.0.0
python3 -B "$folder/bench_support_pruning.py" "$cado" > /tmp/full-q.jsonl
python3 -B "$folder/bench_support_pruning.py" "$cado" --training-file /tmp/full-q.jsonl > /tmp/pruned-q.jsonl
python3 -B "$folder/bench_support_pruning.py" "$cado" --training-file /tmp/full-q.jsonl --replicate > /tmp/replicate-q.jsonl
python3 -B "$folder/summarize_q_pruning.py" /tmp/full-q.jsonl /tmp/pruned-q.jsonl --replication /tmp/replicate-q.jsonl
~~~
