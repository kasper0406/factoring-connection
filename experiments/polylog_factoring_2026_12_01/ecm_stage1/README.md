# Grouping stage-one ECM primes into shorter differential chains

Grouping primes reduced GMP-ECM's estimated multiplication count by 0.38–0.56% at four held-out stage-one bounds. The ordinary and grouped chains tied on CPU time within measurement uncertainty. The isolated comparison used the same C point arithmetic and the same instruction interpreter for both. On a fresh 64-input crossover the grouped program took 0.06% more CPU time at the median, with a 95% interval from 0.86% less to 0.54% more.

## The rule

Stage one of the elliptic curve method (ECM) computes the point multiple `[E]P`, where `E = lcm(1,…,B₁)`. GMP-ECM 7.0.6 can compute this one prime factor of E at a time, with a generated Lucas chain for each prime. Each chain is a sequence of point doublings and differential additions. An addition uses the two points and their known difference.

I used the language model to propose a search over chains for composite blocks. The model saw the scalar structure and the operation costs. The search and all decisions about accepting chains then ran deterministically. There was no per-input inference or external API call.

Start with consecutive scalar coefficients 1 and 2, and repeatedly form the sum of the current pair. Keeping the larger coefficient together with the sum gives the Fibonacci recurrence. Keeping the smaller one occasionally reaches different endpoints. In either case the discarded coefficient is the known difference for the next addition. Search at most 36 additions after the initial doubling, with at most three departures from the Fibonacci rule. Keep a shortest generated chain for each endpoint. Factor the endpoints and retain composite blocks whose chain beats the sum of the vendor's prime-chain costs. Use the upstream weights of six modular multiplication equivalents per differential addition and five per doubling. These weights count a squaring like a multiplication. [GMP-ECM arithmetic and cost model](https://sources.debian.org/src/gmp-ecm/7.0.6%2Bds-2/ecm.c)

For each bound, pack blocks greedily under the exact prime multiplicities of E. Try sorting by absolute savings and by savings per consumed prime, use the lower total cost, and leave 2 and 3 at the front in their ordinary order. Replay the remaining primes using the vendor chains. The planner checks every selected instruction's integer coefficients, including every required difference, and checks the total scalar with an independent LCM. For example, 139 × 461 can be handled by a single chain costing 137 units. The two vendor chains together cost 141.

The search visited 32,871 distinct endpoints and found 1,348 composite candidates with positive savings for the prime table through 20,000. Building this catalogue took 0.26 CPU seconds. Packing and checking the scalar took 1–117 ms per held-out bound, reusable across curves. These times exclude vendor table generation, serialization and I/O. Development used bounds 256, 1,024 and 4,096. The depth, deviation cap, weight model and packing rules were then fixed.

## Arithmetic on held-out bounds

| Stage-one bound | Composite blocks | Ordinary cost | Grouped cost | Reduction |
|---:|---:|---:|---:|---:|
| 700 | 24 | 8,643 | 8,603 | 0.46% |
| 2,200 | 71 | 27,295 | 27,141 | 0.56% |
| 6,700 | 200 | 84,329 | 83,903 | 0.51% |
| 16,000 | 339 | 202,720 | 201,946 | 0.38% |

At 16,000, grouping removes 1,812 doublings while adding 1,381 differential additions. The net saving depends on how expensive an addition is relative to a doubling on the actual machine. The break-even ratio from those two counts is 1.312. The upstream model uses 1.2. Memory traffic, modular additions and interpreter costs also enter elapsed time.

## Paired timings

The first run used 48 separately generated Suyama curves, one on each balanced synthetic semiprime, with six inputs per combination of bound and modulus size (192 or 384 bits). Each of five rounds shuffled the cases and arm order. Each process warmed up once, then we recorded the median of three full stage-one evaluations. Timings include workspace allocation and final inversion or gcd. Both replay arms preload the tape. The native Lucas arm reads and decodes its table inside the native stage. Curve setup and tape preparation/loading are outside the replay timer. The native code also includes ordinary stage bookkeeping. The stored times cannot be used as single-curve startup costs.

| Comparison | Median paired CPU time, grouped / control | 95% interval | Cases where grouped was faster |
|---|---:|---:|---:|
| Grouped vs ordinary prime chains, same runner | 0.9968 | 0.9874–1.0062 | 26/48 |
| Grouped replay vs native GMP-ECM with Lucas table | 0.9667 | 0.9502–0.9737 | 44/48 |
| Grouped replay vs native GMP-ECM using PRAC | 0.8169 | 0.7999–0.8380 | 48/48 |

The same-runner row isolates the change in chains. The other rows also change how the program obtains and executes its instructions. All four arms call upstream GMP-ECM point and modular arithmetic. Each interval resamples inputs within bound and modulus-size groups and takes a pooled median of the paired log time ratios. Each input contributes one estimate. Timing was on one pinned logical CPU of an Intel Xeon Platinum 8573C.

A second experiment used 64 fresh curve/modulus pairs across the same eight cells. It loaded both tapes once, discarded a four-evaluation warm-up, then ran 12 consecutive four-evaluation blocks per input in ABBA order, alternating which method represented A across cases. Within each block we compared the geometric means of the symmetric timing positions. The median CPU time ratio was **1.0006** (95% interval **0.9914–1.0054**, 31/64 faster). Wall time gave **0.9984** (0.9908–1.0056). Intervals describe the sampled inputs on this host. The experiment did not time stage two, full factorization or selection of a productive curve.

## Factor and point checks

The four original arms agreed on all 48 timed inputs and 40 additional small-factor cases. An independent affine implementation over the two known prime fields checked one timed input per cell and all 40 small cases. It matched the native and replay outcomes on 47/48 of those independent checks. Among the small cases, the affine endpoint predicted 24 proper factors, nine gcds equal to N, and seven finite results. Every implementation recovered all 24 predicted factors, and all four found one extra proper factor. Both tapes also agreed on every result throughout the 64-input crossover.

The extra factor was 103,947,047 at bound 700. The affine endpoint is finite modulo both primes. Tracing the two replays modulo that factor showed that a differential addition had a difference point at infinity and produced undefined projective coordinates (0,0) although the affine sum was finite. This happened at instruction 279 in the ordinary chain and 773 in the grouped chain. The zero denominator eventually exposed the same genuine factor through the gcd. Equality of the formal integer scalars alone does not guarantee identical exceptional factors for every input. The raw case and both traces are included. [Checks](results/checks.json) · [Trace](results/exception.json)

## Implication for factoring complexity

After k additions or doublings the largest absolute scalar coefficient reachable from 1 is at most 2ᵏ. Computing this exact E by such a chain therefore needs at least log₂ E steps. The prime number theorem gives log E = ψ(B₁) ∼ B₁, and binary multiplication already uses O(B₁) group operations. This proves a linear-in-B₁ barrier for shortening the exact scalar chain in this model. It leaves open improvements to the chance of obtaining a factor per curve or algorithms that use other information. The experiment offers no evidence of a change in the factoring exponent.

Batching primes in ECM has published precedents. Bernstein, Birkner, Lange and Peters batch primes to improve signed-window chains on Edwards curves. Bos and Kleinjung generate and combine addition-subtraction chains for Edwards ECM. The test here measures a bounded search for Montgomery differential chains against GMP-ECM's per-prime Lucas tables. It establishes no record against other ECM implementations. [ECM using Edwards curves](https://eprint.iacr.org/2008/016) · [ECM at Work](https://eprint.iacr.org/2012/089) · [GMP-ECM Lucas chain generator](https://github.com/sethtroisi/gmp-ecm/blob/main/LucasChainGenerator/README)

## Reproduction

Tested on x86-64 Linux with GCC 14.2, GMP 6.3.0, Python 3.12 and python-flint 0.9.0. Use the configured GMP-ECM 7.0.6 release and its matching static library. The measured build used the upstream source tarball (SHA-256 `7d20ece61ab6a20ad85f2c18064cabd77dc46a96ff894b5220dbb16e4666e8a5`) and Debian's 7.0.6+ds-1 amd64 libecm1-dev archive (package SHA-256 `3c6b2d68b4ae8f2aaffd2b0d61d6cb9032c4de35c2c46228d6b12f83ab1528f5`). Set ECM_SRC to the extracted release directory after running `./configure --disable-shared` and ECM_LIB to the full path to libecm.a. Run the following from this experiment directory. [GMP-ECM source release](https://gitlab.inria.fr/-/project/24244/uploads/ad3e5019fef98819ceae58b78f4cce93/ecm-7.0.6.tar.gz)

```bash
study=$(mktemp -d)
mkdir -p "$study/stock" "$study/optimized" "$study/results"
gcc -D_GNU_SOURCE -O2 -pthread "$ECM_SRC/LucasChainGenerator/src/LucasChainGen.c" -lm -o "$study/LucasChainGen"
(cd "$study/stock" && ../LucasChainGen -B1 20000 -nT 1)
gcc -O3 -I"$ECM_SRC" chain_bench.c "$ECM_LIB" -lgmp -lm -o "$study/bench"
"$study/bench" dump 20000 "$study/stock/Lchain_codes.dat" > "$study/vendor.chains"
python plan.py "$study/vendor.chains" "$study/plans" 256 700 1024 2200 4096 6700 16000
python measure.py "$study" "$study/results"
python summarize.py "$study/results"
python crossover.py "$study" "$study/results"
python trace_case.py "$study/plans" "$study/results/checks.json"
```

The vendor table SHA-256 was `4e31a4b0c77b2e01d758b7c63a9c311d880a5eaa01dc29d5efa90aa0523c1a31`. The decoded prime chains hashed to `e42585bfeecb1761148c0dfe559c74935234a6d5709560c2195159f1419e1e3f`. The raw timing samples and per-cell summaries are in [results](results).
