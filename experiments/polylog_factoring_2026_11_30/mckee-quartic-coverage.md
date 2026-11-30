# Predicting McKee multipliers by ideal class

For an input-dependent prime $d=N-a^2\equiv1\pmod8$ near $N^{2/3}$, a supplied useful multiplier $k\le B=\lfloor\sqrt{4d/3}\rfloor$ is cheap to verify. We found an arithmetic rule for ranking the multipliers and an additional rejection rule when the common residue of the two primes modulo four is known. An exact search produced the top 64 without scanning the interval. On fresh 56-, 64- and 80-bit inputs, neither ordering of those 64 produced a split. [Previous existence and sparsity bounds](adaptive-euler-multipliers.md) · [McKee, §§2–4](https://doi.org/10.1112/blms/28.4.351) · [Prospective protocol and cohorts](mckee-quartic-protocol.md)

## What a multiplier predicts

Let $N=pq$ be a product of distinct odd primes, with $p,q>B$, $\gcd(a,N)=1$, and $d$ as above. Write $G$ for the ideal class group of $\mathbb Z[\sqrt{-d}]$, which is the full ring of integers. Fix the choice of prime ideals $P,Q$ by $(a+\sqrt{-d})=P Q$. Hence $[Q]=[P]^{-1}$. The ideal for the orientation that can split $N$ is $J=P\bar Q$, up to conjugation, and $[J]=[P]^2$. A primitive ideal here means an integral ideal not contained in $(m)$ for any rational integer $m>1$.

A primitive unit point $x^2+dy^2=kN$ giving a split supplies a primitive ideal $I$ of norm $k$ with $[I]=[J]^{-1}$, after a choice of conjugation. Conversely, for any such $I$, the integral principal ideal $JI$ has a generator of norm $kN$. Its coordinates are relatively prime: the norm factors $k,N$ are coprime and the two ideals are primitive. A coordinate divisible by $p$ or $q$ would force both coordinates divisible by that prime. Neither coordinate is zero since $kN$ contains both $p,q$ to odd valuation and $d$ is a unit there. Taking absolute values gives a useful positive representation. Thus candidate $k$ covers precisely the set of ideal classes of its primitive norm-$k$ ideals, with inversion having no effect on the set.

**Exact count.** For $k$ passing the two earlier local tests ($k$ square modulo $d$, and $-d$ square modulo $k$), every odd prime divisor splits. At each odd prime power the entire power must be placed at one prime ideal or its conjugate, giving two choices. The prime 2 is ramified and occurs at most once. All choices lie in $G^2$, by the genus character $(d/k)=1$, also valid at 2 as $(d/2)=1$. If $s(k)$ counts the distinct odd primes dividing $k$, there are $2^{s(k)}$ primitive ideals and **all $2^{s(k)}$ belong to distinct classes** at this bound.

To see the last assertion, suppose two such ideals $I,I'$ of the same norm are equivalent. Then $I\bar I'=(u+v\sqrt{-d})$ with $k^2=u^2+dv^2$. Since $k^2\le4d/3$, $|v|\le1$. If $v=0$ then $I\bar I'=(k)=I'\bar I'$, hence $I=I'$. Otherwise $(k-u)(k+u)=d$. Since $d$ is prime, this forces $k=(d+1)/2>B$ for our $d\ge17$. This proves the count without assuming that the hidden prime ideal is random. The count ranks a candidate by how many classes it could cover. The actual input's target class can have a different distribution.

## A sign from the residue of the hidden primes

Gauss genus theory for discriminant $-4d$ gives cyclic 2-primary part. Since $d\equiv1\pmod8$, its order is divisible by four, and $G/G^4$ is cyclic of order four. The genus sign of $[P]$ is $(-4/p)$. Thus if both factors are $1\bmod4$, the target $[P]^2$ belongs to $G^4$. If both are $3\bmod4$, it belongs to $G^2\setminus G^4$. Call these signs $+1$ and $-1$. Both types can have $N\equiv1\bmod4$. The experiment supplies the type in the promised arm only. Earlier project work studied discriminants containing the unknown factorization of $N$. Here the discriminant is $-4d$ with known prime $d$. [Form class group of discriminant $-4d$, §4.6](https://web.math.ku.dk/noter/filer/phd06db.pdf) · [Earlier genus-theory audit](../../notes/genusleak_results.md)

These rules compute all possible signs for the candidate using its prime factorization.

- For an odd split prime $\ell\equiv1\bmod4$, write $\ell=u^2+v^2$ and take $i_d^2=-1\bmod d$. Kaplan, Williams and Yamamoto's Theorem 1 gives the sign of either orientation as the Legendre symbol $( (u+v i_d)/d )$. Raise the sign to the exponent of $\ell$ in $k$. Cornacchia's algorithm supplies $u,v$.
- For a split prime $\ell\equiv3\bmod4$, its orientations are the two odd exponents in the cyclic quotient of order four. An even exponent $e$ in $k$ contributes $(-1)^{e/2}$. If $e$ is odd, swapping that orientation toggles the sign of the whole candidate. Exactly half of the candidate's classes then have each sign.
- For $\ell=2$, the order-two class belongs to $G^4$ exactly when the class number is divisible by eight. The Barrucand–Cohn criterion gives this precisely when $d=u^2+32v^2$. Check the representation by Cornacchia at the public prime $d$.

With no odd-exponent orientation that toggles the sign, multiply the fixed signs. The promised score is $2^{s(k)}$ for a matching fixed sign, zero for a mismatch, and $2^{s(k)-1}$ when both are possible. The unrestricted score always equals $2^{s(k)}$. Signs can be computed without factoring $N$. Table generation or streaming from known prime factors accounts for the work on $k$. [Kaplan, Williams and Yamamoto, Theorem 1](https://people.math.carleton.ca/~williams/papers/pdf/135.pdf) · [Barrucand–Cohn criterion and class-group background](https://discovery.ucl.ac.uk/id/eprint/10048219/1/Acta_Arithmetica_Final_Version.pdf)

## How far a class filter can go

For every eligible sufficiently large $d$, each sign still admits $d^{1/2-o(1)}$ different candidate multipliers below $B$. Every ideal class contains a reduced primitive form with leading coefficient $k\le\sqrt{4d/3}$. Its norm-$k$ ideal is primitive. For a class in $G^2$ both local tests hold, using the middle coefficient for the square root of $-d\bmod k$ and the genus character for $k\bmod d$. Each sign comprises $h(-4d)/4$ classes. A single $k$ can cover at most $2^{s(k)}=d^{o(1)}$. Siegel's unconditional, ineffective bound $h(-4d)\gg_\epsilon d^{1/2-\epsilon}$ now gives the claim. At the McKee scale this leaves $N^{1/3-o(1)}$ candidate values even with the correct sign. This is a lower bound on the survivor count. It imposes no running-time lower bound on algorithms that predict the specific class arithmetically. [Reduced-form bound in McKee](https://doi.org/10.1112/blms/28.4.351) · [Siegel's class-number bound, Griffin, Ono and Tsai](https://uva.theopenscholar.com/files/ken-ono/files/griffinonotsai.pdf)

For a uniform target class in a promised coset, any single $k$ therefore succeeds with probability at most $d^{-1/2+o(1)}$. This is a model for assessing coverage. We did not assume or prove equidistribution of $[P]^2$ for primes dividing the actual input-dependent $a^2+d$. Also, if a known genus character puts $[P]$ in $gH$ for an index-two subgroup $H$, then squaring puts it in $g^2 H^2$. The map $G/H\to G^2/H^2$ is onto. Consequently that one promise can supply at most one bit of class restriction from squaring, even in a higher 2-power quotient.

## What the fresh tests found

The sign census used 64 balanced synthetic semiprimes, equally divided between the two residue promises and four bit sizes. The prescribed 256 starting positions supplied a prime label on 62. On them, both earlier local tests admitted 108,235 candidates. Of these, 31,146 admitted both quartic signs. The correct promise retained 69,648 and all 69 useful primitive multipliers. The number of subsequent integer square tests fell from 130,287 to 84,774. There were zero seed or coordinate gcds. Counts exclude label-search failures and include the work to establish both positive and negative census results. [Census records](../raw/smoothenum/mckee_quartic.jsonl)

The ranking held out 96 additional inputs. Three had no prime label within the budget, leaving 93 paired comparisons. The table shows pooled first hits through each candidate budget and the per-input median fraction of the pool searched before the first hit. The input-specific candidate list was ordered before using its known answer for scoring. Group-specific results are available from the verifier.

| Candidate order | Split by 16 | Split by 64 | Split by 256 | Median first rank | Median fraction |
| --- | ---: | ---: | ---: | ---: | ---: |
| Two local tests, increasing $k$ | 3 | 28 | 53 | 202 | 53.0% |
| Two local tests, class coverage | 7 | 34 | 54 | 153 | 41.3% |
| Correct sign, increasing $k$ | 15 | 36 | 57 | 115 | 51.4% |
| Correct sign, coset coverage | 20 | 38 | 62 | 97 | 44.0% |

At a budget of 64, unrestricted coverage gained ten targets and lost four relative to increasing order on the same 93 inputs. With the promise, reordering the filtered pool gained nine and lost seven. At 48 bits, unrestricted increasing order and unrestricted coverage each split 0/22 by 64 candidates and 2/22 by 256. The pooled gain depends on input size. The full-list implementation sieves and sorts the candidate space and these rank comparisons omit that setup cost. The tables count arithmetic work and hits. No end-to-end improvement over NFS was measured. [Holdout records](../raw/smoothenum/mckee_coverage_holdout.jsonl) · [Search](check_mckee_quartic.py)

## Generating the ranked prefix directly

For a fixed number $j$ of distinct odd split primes, start with the product of the smallest $j$ such primes. A min-heap generates larger $k$ by increasing a prime exponent, advancing a prime to the next split prime while preserving strict order, or including the ramified factor 2 once. Every factorization is reachable by advancing the rightmost prime first, then increasing exponents. Every edge increases the product. Deduplication by product and the cutoff $B$ give exactly that tier in increasing numerical order. Discard candidates with the wrong genus. For unrestricted coverage, visit tiers in decreasing $j$. With the promise, candidates admitting both signs are deferred one tier and merged in numerical order. These steps preserve the complete sort order and allow early termination.

The first 64 candidates, or the whole pool when smaller, agreed exactly with full sorting in both arms on all 93 labeled holdout inputs. An additional 48 fresh inputs at 56, 64 and 80 bits tested just these prefixes. The search found a prime label on 47/48; neither arm split any of the 47. At 80 bits the median full bound was 112,762,607. The unrestricted generator popped a median of 127 heap entries and checked 57.5 odd primes for splitting to emit the first 64; the promised generator popped 9,104 and checked 426.5. Counts exclude label search, modular square roots, heap insertions and other arithmetic, so they are not time measurements. The implementation gives no worst-case polylogarithmic bound for generating the prefix. [Generator](stream_mckee_coverage.py) · [Paired prefix verification](../raw/smoothenum/mckee_coverage_stream_holdout.jsonl) · [Larger inputs](../raw/smoothenum/mckee_coverage_stream.jsonl)

The independent verifier enumerates reduced forms and compares squares and fourth powers using PARI. It checks all 6,263 candidate norms in all 133 prime discriminant parameters $17\le d\le4096$, $d\equiv1\bmod8$, covering 4,408 reduced forms. For the sign census and ranking holdout, post-search verification recovers all useful modular roots using the synthetic factors and confirms every saved primitive point. A separate modular-root implementation checks the actual prefix square tests and splits on both streaming cohorts. [Verifier](verify_mckee_quartic.py)

Run from the repository root with Python, python-flint, gmpy2, SymPy, and PARI/GP on PATH.

~~~sh
study=experiments/polylog_factoring_2026_11_30
python3 -B "$study/check_mckee_quartic.py" > /tmp/mckee-quartic.jsonl
python3 -B "$study/check_mckee_quartic.py" --holdout > /tmp/mckee-coverage.jsonl
python3 -B "$study/stream_mckee_coverage.py" --verify-holdout > /tmp/mckee-stream-check.jsonl
python3 -B "$study/stream_mckee_coverage.py" > /tmp/mckee-stream-large.jsonl
python3 -B "$study/verify_mckee_quartic.py" /tmp/mckee-quartic.jsonl /tmp/mckee-coverage.jsonl --streams /tmp/mckee-stream-check.jsonl /tmp/mckee-stream-large.jsonl
~~~

The [class-character coefficient study](mckee-theta-readings.md) gives a precision target for identifying which class an individual input needs, and tests a cubic-field calculation for one such reading.
