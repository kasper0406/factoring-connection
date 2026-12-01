# Adding relations to an existing NFS matrix

**November 30, 2026.** A classical source of extra rows produced a verified factor on a public CADO test. A search inspired by targeted ideal descent produced 11 fresh smooth rows on the same cubic. Every fresh row had a prime or prime ideal with odd valuation that appeared only in that row. Even allowing every applicable good, completely split prime relation gave zero new dependencies from those 11 rows. [Free-row data](../raw/smoothenum/free_relation_supply.jsonl) · [Quadratic search and witnesses](../raw/smoothenum/cubic_quadratic_rows.jsonl)

## A positive control that goes through the square root

**Proved for these inputs.** A rational prime that splits completely and is unramified in the number field gives a row without a search over sieve coordinates. On the rational side the element is the prime itself. Its algebraic principal ideal is the product of the distinct ideals above it. Both elements map to the same residue modulo the input. Free relations and combining partially smooth rows that share large primes were already described by Lenstra, Lenstra, Manasse and Pollard. CADO implements free relations. [Original NFS paper](https://www.williamstein.org/edu/Spring2004/129/references/Lenstra-Lenstra-Manasse-Pollard-The%20number%20field%20sieve.pdf) · [CADO implementation](https://github.com/cado-nfs/cado-nfs/blob/692ecb7e62f0f3bdab88ee44cc60b8ded0ea1a1b/sieve/freerel.cpp)

We took the 2,224 ordinary rows and 79 free rows from CADO's public cubic square-root fixture. Order ordinary rows by the SHA-256 hash of their signed decimal coordinates. Compute binary row dependencies using the columns actually stored in the fixture. Each row count below means the indicated prefix of that same order. This fixture has already undergone filtering, and the prefix with an informative transition was identified by inspecting several prefix sizes. This is a retrospective test of the mechanism. [Pinned CADO data](https://github.com/cado-nfs/cado-nfs/tree/692ecb7e62f0f3bdab88ee44cc60b8ded0ea1a1b/tests/sqrt/test-sqrt)

| Ordinary rows | Dependencies without free rows | With all 79 free rows |
| ---: | ---: | ---: |
| 2,050 | 0 | 0 |
| 2,100 | 0 | 42 |
| 2,150 | 12 | 91 |
| 2,224 | 82 | 161 |

At 2,100 rows, no single free row or pair of free rows closes a dependency. To verify this, reduce the 79 parity vectors modulo the span of the 2,100 ordinary ones. The 79 remainders are nonzero and pairwise distinct, yet span only 37 dimensions. This accounts for all 42 new dependencies. Adding 16 quadratic characters, the rational sign, and the parity of the number of ordinary rows leaves 38. The second basis vector tested yielded an exact algebraic square, a rational square, and a proper gcd. It uses 944 ordinary and 16 free rows. The resulting residues are
$$
x=601605362933903078205004270463,\qquad y=711417835358665392620862087276.
$$
They satisfy $x^2=y^2\pmod N$ with $N=1000000008500000023430000020691$ and $\gcd(x-y,N)=100000000660000001089$. The other factor is $10000000019$. The public input has a repeated prime factor. The checker computes the number-field square root independently with PARI and verifies it by exact squaring before taking the gcd. It uses the polynomial and coordinates, with no supplied factor or precomputed dependency. [Checker](check_free_relation_supply.py)

**Proved for our C61 sample.** In the project's archived 4,473 ordinary rows, adding all 337 good scalar rows for completely split primes up to 78,682 gave zero dependencies. Extending to 262,144 gave 983 free rows and still zero dependencies. Only 86 of those 983 had every required column already present. Free rows for distinct rational primes have disjoint columns. If any column of such a row is missing from the pool of ordinary rows, that free row cannot participate in a dependency. The checker includes all rational and good algebraic parity columns. Ignoring further constraints only makes a dependency easier to find. [Earlier analysis of the archive](sieve-ideal-repair.md)

## Giving a partially split prime an extra use

**Proved local identity.** For a good prime $p$ with splitting type $(1,2)$ in a cubic field, write $(p)=\mathfrak p_1\mathfrak p_2$ with residue degrees one and two. A primitive linear sieve element $a-b\theta$ cannot be divisible by $\mathfrak p_2$. At that ideal $\theta$ lies outside the prime field. If $p\mid b$, primitivity ensures $p\nmid a$. Thus the scalar row for $p$ alone introduces an unmatchable degree-two column. A monic quadratic $Q$ reducing to the irreducible quadratic factor of the cubic modulo $p$ **can** hit the ideal. If $Q(\theta)$ has odd valuation there, multiplying the row by the scalar row for $p$ cancels that column and toggles the rational $p$ and the degree-one column $\mathfrak p_1$. For these monic quadratic elements in a cubic, the same identity handles every odd good degree-two valuation. Norm valuations at a degree-two ideal are weighted by two.

The new descent papers motivate choosing an ideal and arranging how its remaining obligations will be met. Higher-degree sieve elements and special-prime lattices have prior art, particularly for discrete logarithms. The identity above is standard ideal arithmetic. Here we tested its effect on an integer-factorization matrix and an adjacent polynomial choice. [KeyBreak, multilevel descent](https://crypto.sjtu.edu.cn/factoring.pdf) · [Sulmone and Astra, §§14–20 and 27](https://github.com/sulmone/ai-research/blob/12a530d8c7af26aeb7a58b1ae88704defeadf433/rigorous-factoring/paper-t3/paper.pdf) · [McGuire and Robinson, higher-dimensional sieving](https://arxiv.org/abs/2001.10860)

**Experimentally supported.** Use the first 24 good primes above 100 of splitting type $(1,2)$. If the monic quadratic factor modulo $p$ is $x^2+ux+v$, lift each centered coefficient by $ip,jp$ with $-32\le i,j\le32$. The paired control keeps $u$ and uses the next constant term whose quadratic is irreducible modulo $p$, then makes the same lifts. This forces a factor $p^2$ in the target algebraic resultant. Both arms test all their distinct monic quadratics for smoothness on both sides. Thirty candidates occur in both arms.

| Smoothness bound | Target tests | Control tests | Rational smooth, target / control | Both smooth, target / control |
| ---: | ---: | ---: | ---: | ---: |
| 16,384 | 101,385 | 101,379 | 104 / 96 | 0 / 0 |
| 131,100 | 101,385 | 101,379 | 769 / 811 | 11 / 0 |

The second cutoff, printed in the fixture's Murphy score, was tried after inspecting the smaller cutoff. It reuses the same candidates. All 11 targeted successes had odd valuation at the selected degree-two ideal, and all 11 were corrected. We then tested the new rows against 2,050, 2,100 and 2,224 ordinary rows together with the 79 free rows. Each fresh row had a private odd-valuation column at every prefix. All three added dependency counts were zero, even after discarding bad-prime, sign and character constraints. We also supplied every additional good completely split scalar row that could participate in a dependency of the combined pool. The added dependency counts stayed zero. The denominators involved in using nonmonic defining polynomials are covered by excluding leading-coefficient primes on the algebraic side.

**Open.** On this sample every individual quadratic-ideal repair worked. A stronger target would control the other primes it introduces as well. The relevant quantity for a batch of $k$ new rows is exactly $k$ minus their rank after reduction modulo the old row span. The CADO control shows why selecting only rows that close a dependency individually can miss a productive batch. The fresh test covers one cubic, two finite boxes of lifts per prime (target and control), and two cutoffs. It measures norm tests and ranks. It provides neither a time comparison with CADO sieving nor a new asymptotic constant.

## Reproduce

From the project root with Python, python-flint, gmpy2 and PARI/GP on the path, run

~~~sh
base=https://raw.githubusercontent.com/cado-nfs/cado-nfs/692ecb7e62f0f3bdab88ee44cc60b8ded0ea1a1b/tests/sqrt/test-sqrt
curl -fsSL "$base/c30.purged.gz" -o /tmp/c30-free-supply.purged.gz
git show HEAD:experiments/raw/smoothenum/c61.poly > /tmp/c61-free-supply.poly
git show HEAD:experiments/raw/smoothenum/c61_las_fixed.rels > /tmp/c61-free-supply.rels
python3 -B experiments/polylog_factoring_2026_11_30/check_free_relation_supply.py /tmp/c30-free-supply.purged.gz /tmp/c61-free-supply.poly /tmp/c61-free-supply.rels
python3 -B experiments/polylog_factoring_2026_11_30/check_cubic_quadratic_rows.py /tmp/c30-free-supply.purged.gz
~~~

The archived C30 data hash is checked by both scripts. The first script also accepts an explicit GP path with `--gp`. The second independently verifies the two polynomial resultant formulas agree for every successful candidate and records the $(u,v)$ witnesses. [Quadratic checker](check_cubic_quadratic_rows.py)
