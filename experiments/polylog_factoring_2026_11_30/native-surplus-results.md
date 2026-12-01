# How much are more sieve relations worth?

Doubling the number of special-prime intervals beyond the first accepted prefix yielded a median **85% more raw relations** and **20% fewer nonzeros** in the resulting sparse matrix. The median time charged through the first verified factor rose **31%**. Every larger prefix produced a lighter sparse matrix on every input. The first accepted prefix was fastest on each of the twelve inputs. The inputs were small balanced semiprimes, six at 110 bits and six at 118 bits. All 48 prefix solves returned a verified proper divisor. [Design fixed before the run](native-surplus-protocol.md) · [Measurements](../raw/smoothenum/native_surplus_prefixes.jsonl)

| Special-prime intervals relative to the first accepted prefix | Raw relations | Sparse matrix nonzeros | Time to first factor | Inputs faster |
| --- | ---: | ---: | ---: | ---: |
| 1× | baseline | baseline | baseline | — |
| 1.25× | +24% | −10% | +9% | 0/12 |
| 1.5× | +45% | −15% | +16% | 0/12 |
| 2× | +85% | −20% | +31% | 0/12 |

Each percentage is the median of twelve paired ratios minus one. The pool expands in equal intervals of special primes, rounded up to the next whole interval when necessary. Their relation yields vary. Raw counts include duplicates, which CADO removes before filtering. Matrix weight counts nonzeros in the sparse block passed to block Wiedemann.

**The cost in seconds.** Across inputs, the mean sieving time rose from 1.045 s to 1.999 s and the mean filtering time rose from 0.193 s to 0.272 s at the largest prefix. The block Wiedemann invocation averaged 1.132 s at the first prefix and 1.129 s at the largest. These tiny solves included launching CADO's solver and its subprocesses. Mean total charged time went from 3.181 s to 4.205 s. Changes of a few milliseconds in a single stage are within the resolution of this one-observation-per-input design for comparing policies.

**What the experiment measures.** Each input started with a deterministic cubic and rational linear polynomial. CADO 3.0.0 ran the sieve, deduplication, purge, merge, replay, sparse solve, characters, algebraic and rational square roots, and gcd. The Python driver checked each returned divisor directly against the original integer. We retained identical nested prefixes for each input. Total times charge the measured common setup, cumulative collection and earlier failed filter checks, then the appropriate prefix's measured filtering and solve through its first factor. Four successive full factorizations would charge unrelated policies for one another's solves. The stage totals here charge each policy for its own work. Each prefix's solve took place in a separate directory and solve order was shuffled. Shared file caches and one timing per input limit precision. The comparison covers ordinary collection at and above the first prefix accepted by the default purge target, a surplus of 160. It does not locate a global optimum or test alternate relation generators. [Source](bench_native_surplus.py) · [Validator and statistics](summarize_native_surplus.py)

**Why scaling matters.** At record sizes the sparse solve and its memory requirements can be large enough to justify extra sieving. The RSA-768 team measured about 253 million rows and 37.3 billion nonzeros for one restricted relation set, compared with 193 million and 27.8 billion in their selected matrix. That comparison measured matrix quality. It did not time both choices from collection through factorization. [Kleinjung et al., §2](https://members.loria.fr/EThome/files/rsa768.pdf) · [Cavallar on filtering strategies](https://ir.cwi.nl/pub/4456/)

## Reproduce

Use the same CADO-NFS 3.0.0 build and Python environment as the [preceding benchmark](sieve-stopping-results.md). The root passed below is the installation directory containing the sieve, filter, linalg and sqrt subdirectories. Its shared libraries, including gf2x and bblas, must be resolvable by the dynamic loader. Each call pins the process and its descendants to one available logical CPU. The measured host used an Intel Xeon Platinum 8573C.

~~~sh
folder=experiments/polylog_factoring_2026_11_30
for bits in 110 118; do
    python3 -B "$folder/bench_native_surplus.py" /usr/local/lib/cado-nfs-3.0.0 --bits "$bits" || exit 1
done > /tmp/native-surplus.jsonl
python3 -B "$folder/summarize_native_surplus.py" /tmp/native-surplus.jsonl
~~~
