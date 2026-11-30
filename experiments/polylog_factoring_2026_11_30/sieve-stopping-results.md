# Do extra sieve relations reduce time to the first factor?

The singleton-targeting rule had a geometric mean speedup of **1.001×** over ordinary ordering on 24 held-out balanced semiprimes. The 95% paired input bootstrap interval was **0.910–1.093×**. Waiting for eight dependencies also failed to establish a time saving. All 192 timed runs returned a proper divisor. On the original archived quadratic-repair problem, both strategies found a split before any of the eleven quadratic rows contributed to the successful dependency. [Frozen design](sieve-stopping-protocol.md) · [Raw holdout measurements](../raw/smoothenum/sieve_stopping_times.jsonl) · [Fixture measurements](../raw/smoothenum/repair_stopping_times.jsonl)

## Fresh inputs

Twelve 84-bit and twelve 96-bit semiprimes were generated deterministically from a holdout seed. Each arm received only the integer, ran twice per input on a single pinned logical CPU and used a fresh working directory. Arm order was shuffled per input and reversed for the second pass. Wall time includes generating a simple cubic polynomial, constructing its factor base and free relations, choosing special primes, CADO lattice sieving, parsing, eliminating rows and checking square roots. We used CADO's native siever with a small custom incremental matrix and PARI square-root implementation. The repetitions shared the operating system's file cache. [Benchmark](bench_sieve_stopping.py)

| Collection and selection rule | Mean seconds to split | Inputs faster than ordinary | Median paired speedup | Geometric mean speedup (95% interval) |
| --- | ---: | ---: | ---: | ---: |
| Ordinary order, try each dependency immediately | 0.569 | — | 1.000× | 1.000× |
| Target singleton algebraic columns | 0.570 | 14/24 | 1.021× | 1.001× (0.910–1.093) |
| Ordinary order, gather eight, try in discovery order | 0.575 | 10/24 | 0.995× | 0.991× (0.982–1.001) |
| Ordinary order, gather eight, try shortest support first | 0.577 | 15/24 | 1.009× | 0.991× (0.898–1.087) |

Speedup is ordinary time divided by the alternative time, after averaging the two repetitions for each input and arm. The geometric mean gives the inputs equal weight. Intervals use 20,000 bootstrap resamples of paired inputs within each bit size. Targeting was the primary comparison. The other two intervals are exploratory. Operation counts and square congruences agreed across repetitions. [Validation and summaries](summarize_sieve_stopping.py)

**Why the counts and times differ.** Ordinary ordering split 13 inputs on its first dependency, seven on the second, one on the third and three on the fourth. Waiting for eight generated a surplus entirely from the last already-sieved batch on every input. It examined about 14 extra rows on average. Trying those dependencies in discovery order reached the identical successful congruence on all 24 inputs. Trying shortest first changed the successful congruence on 17 inputs, but raised mean square-root attempts from 1.75 to 1.875.

The targeter changed about 36 prime ideals per input relative to the fronts of its own candidate queues. It finished one 16-ideal batch earlier on one input, the same number of batches on 19 and one batch later on four. The scheduling itself averaged only 1.2 ms. The collection cost and the particular square roots that survived mattered more. Ordinary runs averaged 58.7 sieved ideals and 1.75 square-root attempts. Targeted runs averaged 60.7 and 1.71 respectively.

The 20 character columns are a screening device and some bad prime ideals are omitted. Every reported square was independently checked in the cubic field, mapped to the modulus, verified as a congruence of squares and checked for a proper gcd. The benchmark uses a simple polynomial and dense incremental elimination at sizes well below typical NFS use. It measures this implementation and input distribution. A production sparse matrix solve can reward additional relations differently.

## Direct replay of the 11 quadratic repairs

The previous experiment exhaustively collected rows and gave 245 exact dependencies under targeting versus 236 under nearby-prime collection. To measure when the first usable factor appeared, we replayed its pooled, support-filtered experiment with the same archived 2,050 linear rows, 79 free rows, eleven quadratics, 45 requested labels, square-class search and matched nearby-prime control. Each arm receives the archive and saved quadratic candidates, reconstructs their signatures, inserts the old and quadratic rows up front, and streams fresh candidates in blocks of 4,096. Each new dependency is checked immediately. The stopwatch includes loading and reconstruction, collection, elimination and certification. Producing the shared archived inputs belongs to the earlier experiment. This is a terminal-stage measurement on one input with a repeated prime factor. [Original experiment](targeted-dependency-repair.md) · [Replay](replay_repair_stopping.py)

| Rule | Median seconds in four runs | Coordinates tested | Dependencies tried | Fresh linear rows in successful square | Quadratic rows in successful square |
| --- | ---: | ---: | ---: | ---: | ---: |
| Target missing labels | 1.395 | 30,827 | 3 | 3 | 0 |
| Nearby primes | 0.792 | 14,443 | 1 | 3 | 0 |

Both methods found the proper divisor 10,000,000,019 during their first prime lattice. The control used fewer norm tests and square-root attempts. The extra dependencies that distinguished the exhaustive targeted run did not advance the first successful split in this replay.

## Where more relations already help

Large NFS runs can collect surplus relations so that filtering can discard expensive rows and give sparse linear algebra a smaller or lighter matrix. The RSA-768 team reports doing about twice the sieving needed to obtain a usable matrix. Their selected matrix had about 193 million rows and 27.8 billion nonzeros. A restricted subset still sufficed to factor in principle, but produced a matrix with about 253 million rows and 37.3 billion nonzeros. These are measured matrix sizes under different allowed relation sets. They do not establish a net saving in total compute time. Ekkelkamp also studied predicting how many relations are needed from samples. [Kleinjung et al., §§1 and 2.3–2.4](https://members.loria.fr/EThome/files/rsa768.pdf) · [Ekkelkamp, *On the Amount of Sieving in Factorization Methods*](https://ir.cwi.nl/pub/16869) · [Cavallar on filtering strategies](https://ir.cwi.nl/pub/4456/)

A production comparison would take the first collection prefix accepted by the standard filter and larger nested prefixes, run identical filtering and sparse solves on each, and charge each prefix its own sieving cost. Targeted and ordinary collection at equal additional cost could then be compared on held-out inputs. The possible gain is the reduction in filter and solve time after paying for the additional collection.

## Reproduction

The measured Linux host used one logical CPU of an Intel Xeon Platinum 8573C, Python 3.12.14, python-flint 0.9.0, gmpy2 2.3.2 and PARI/GP 2.17.2. The CADO-NFS 3.0.0 binaries came from the project's public GitLab factoring-full image. The SHA-256 digests of las and makefb were `9a7e06e905e80c709846cdc26da9f5f757bd4966075d2661dc7971dbec103113` and `29accf230398931b5eb9c781273908584ebd44cfe02c2cbec2a4be6733683b89`. Set the paths below to executables from your installation. Running the summarizer on the committed JSONL checks every proper divisor and successful modular square, as well as the full paired design.

~~~sh
folder=experiments/polylog_factoring_2026_11_30
raw=experiments/raw/smoothenum
export PYTHONHASHSEED=0
python3 -B "$folder/bench_sieve_stopping.py" --las "$(command -v las)" --makefb "$(command -v makefb)" --gp "$(command -v gp)" --cohort holdout --instances 12 --repeats 2 > /tmp/sieve-stopping.jsonl
python3 -B "$folder/summarize_sieve_stopping.py" "$raw/sieve_stopping_times.jsonl"

fixture=https://raw.githubusercontent.com/cado-nfs/cado-nfs/692ecb7e62f0f3bdab88ee44cc60b8ded0ea1a1b/tests/sqrt/test-sqrt/c30.purged.gz
curl -fsSL "$fixture" -o /tmp/stopping-c30.purged.gz
for arm in target nearby nearby target target nearby nearby target; do
    python3 -B "$folder/replay_repair_stopping.py" /tmp/stopping-c30.purged.gz "$arm"
done
~~~
