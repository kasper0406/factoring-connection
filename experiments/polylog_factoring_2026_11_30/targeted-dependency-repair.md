# Can fresh sieve rows repair the 11 blocked quadratic relations?

**Experimentally supported on the public CADO cubic.** All 11 formerly unusable quadratic rows now occur in separate, exactly certified square dependencies. Each certificate uses its designated quadratic and no other quadratic. Eight of the eleven give a proper gcd in the support-filtered matrix. They use between five and eleven fresh linear rows apiece. No factor of the input, published kernel, or published dependency was used in collection or elimination. [Previous quadratic experiment](extra-sieve-relations.md) · [Raw results and certificates](../raw/smoothenum/targeted_dependency_repair.jsonl)

## The repair

Start with the same deterministic prefix of 2,050 ordinary rows and 79 classical free rows from CADO's already filtered square-root test fixture. The original parity matrix has zero dependencies on that prefix. Exclude the coordinates of all 2,224 archived ordinary rows from every fresh search, including the 174 outside the prefix. A label is a rational prime or a good degree-one algebraic ideal, recorded as its prime and root. Compare the odd labels of each previously collected quadratic with the union of the labels seen in this prefix. Across the eleven there are 45 outstanding labels. Signs, characters and exact square tests follow collection. [CADO fixture](https://github.com/cado-nfs/cado-nfs/tree/692ecb7e62f0f3bdab88ee44cc60b8ded0ea1a1b/tests/sqrt/test-sqrt)

Two sources supply fresh linear elements $a-b\theta$.

1. Generate rows whose rational numerator $G_1a+G_0b$ equals $d k^2$. Its rational parity is known before testing the algebraic norm. Use both signs for $d$, with $|d|$ chosen from 16 small square classes (including 1) and the missing rational primes. For each $1\le b\le4096$ solve $d k^2=G_0b\pmod{G_1}$ by CRT, retaining primitive pairs with $|a|\le524288$. The fixed fixture has $G_1=7\cdot1013\cdot1033$. The code builds the square table for each of these small primes. The square factor of the numerator can contain primes above the bound.
2. For every missing rational prime $p$, enumerate $a\equiv -G_0b/G_1\pmod p$. For every missing algebraic ideal $(p,r)$, enumerate $a\equiv rb\pmod p$. Each progression guarantees an occurrence of the desired divisor. It can still have even valuation. For the common work budget take $1\le b\le\lfloor\sqrt{131072p/320}\rfloor$ and $|a|\le160b_{\max}$. Apply exact rational and algebraic smoothness tests at 131,100. Deduplicate coordinates within each arm before forming its matrix.

For the focused matrices, keep a fresh row when every remaining odd good-ideal and rational-prime label is already present in the old matrix or on the request list. This tests column membership. Gaussian elimination still has to decide which combinations cancel. We also analyzed **all** norm-test survivors, including those bringing unrelated labels. The unrelated-prime control is allowed to keep its own requested labels as well as the original ones. [Collection code](check_targeted_dependency_repair.py)

The project previously considered prescribing the squarefree part of an output, and sieving on special-prime lattices is classical. The recent descent work motivates obtaining rows for specific outstanding ideals. The experiment measures their ability to repair an existing matrix after accounting for both sides. [Prior project survey, W12](../../notes/smoothbuild_results.md) · [Bernstein on lattice sieving](https://cr.yp.to/papers/mlnfs-19950518-retypeset20220326.pdf) · [NFS sieving strategy comparisons](https://eprint.iacr.org/2023/801) · [KeyBreak multilevel descent](https://crypto.sjtu.edu.cn/factoring.pdf)

## First rescue

Choose the old quadratic with the fewest missing labels, breaking ties by fewer missing algebraic ideals and then its recorded order. This selects $x^2+135x+3482$. Its missing labels are the rational primes 6,971 and 109,789.

The prescribed-square-class search produced 6,025 primitive candidates and four rows passing the support filter. The requested-prime search produced 159,283 additional candidates and nine passing rows, seven carrying the first prime and two the second. Either search used alone added zero dependencies, even when retaining its other norm-test survivors. Together the 13 support-filtered rows and the quadratic added **three independent, exactly verified dependencies**. The quadratic-containing one used five fresh linear rows and returned congruent roots with trivial gcd. A separate new dependency split the input. The ordinary neighboring-coordinate control added zero. The nearby-prime control produced one verified splitting dependency, which used only linear and free rows. [Reproducible counts](../raw/smoothenum/targeted_dependency_repair.jsonl)

## Pooled comparison

After the first rescue, apply the same lattice budget per missing label to all eleven quadratics together. Rows collected to meet different requests can be combined. This extension uses the same fixture and includes the pilot target. It is a test on more witnesses, not an independent sample of inputs.

| Collection rule | Distinct fresh coordinates | Algebraic smoothness tests | Norm survivors | Fresh linear rows passing support filter | Original quadratics recovered after keeping all survivors |
| --- | ---: | ---: | ---: | ---: | ---: |
| Requested primes and ideals | 3,587,930 | 1,248,298 | 19,171 | 290 | 11 |
| Nearby primes of matching type | 3,588,830 | 1,248,311 | 19,003 | 287 | 4 |
| Nearby ordinary coordinates | 3,587,930 | 497,102 | 4,050 | 26 | 0 |

The nearby-prime control shares the square-class candidates and replaces each lattice prime with a distinct nearby prime on the same side. On the algebraic side it also matches the number of roots of the cubic modulo the prime. The ordinary control takes the nearest available primitive neighbor at the same $b$, excluding all targeted and archived coordinates. The two lattice arms differ by 13 algebraic smoothness tests. Counts exclude one-time setup, matrix assembly and the cost of computing square roots. Speed of a full siever was not measured.

**Exact verification.** Each matrix includes degree parity, rational sign, good algebraic and rational parity columns, and 24 quadratic characters. For the support-filtered arms we check each resulting basis vector by multiplying the actual elements, taking a rational square root and asking PARI for a square root in the cubic field. We square that root back to the exact element before mapping to the integer modulus. For the full-survivor matrices we certify every new basis direction that involves a quadratic. The remaining full-survivor linear counts are parity-matrix dimensions. [Square-root verifier](repair_square_certificates.py)

| Support-filtered matrix | Exact new dependencies using fresh linear rows and no quadratic | Exact additional dependencies using a quadratic | Total exact new dependencies | Basis vectors giving a proper split |
| --- | ---: | ---: | ---: | ---: |
| Requested primes and ideals | 234 | 11 | 245 | 122 |
| Nearby primes of matching type | 236 | 0 | 236 | 95 |
| Nearby ordinary coordinates | 16 | 0 | 16 | 9 |

The old matrix contributed zero basis vectors in all three runs. Each support-filtered basis vector passed the exact square tests. The targeted arm gained nine total dependencies over the nearby-prime control on these matrices. In the matrices retaining all survivors, the linear-only dimensions were 3,232, 3,122 and 19 respectively. Four individual quadratics were recovered by the nearby-prime control there, including one proper split. All eleven again had separate exact certificates under targeting. GCD counts depend on the basis, and the two tables use different filtered pools.

The monic generator is $z=\ell\theta$ for leading coefficient $\ell=4360$. A linear row contributes algebraic element $\ell a-bz$ and rational numerator $G_1a+G_0b$. A repaired quadratic $x^2+ux+v$ with scalar correction $h$ contributes $h(z^2+u\ell z+v\ell^2)$ and $h(G_0^2-uG_0G_1+vG_1^2)$. A free row contributes the same rational prime on both sides. For even total degree $D$ and rational numerator product $R$, the rational square root maps to $\sqrt R(\ell/G_1)^{D/2}$ modulo the input. The code checks the denominators and the two squares modulo the input. Each quadratic certificate uses exactly one designated quadratic. No nonempty sum of these certificates can be a dependency involving only linear and free rows.

**Scope.** The input is the small public test integer $10000000019\cdot10000000033^2$. All three pooled collection rules produced a proper split. Counts of successful gcds describe the specified basis and depend on basis choice. Repeated recovery of the same factor gives one factorization. Here the evidence for choosing the exact primes is strongest for reviving designated old rows. A scaling result or a wall-clock gain over production CADO remains untested.

## Reproduce

Run from the project root with Python, gmpy2, python-flint and PARI/GP installed. The checker verifies the input fixture hash and reads the 11 quadratic witnesses from the previous experiment.

~~~sh
base=https://raw.githubusercontent.com/cado-nfs/cado-nfs/692ecb7e62f0f3bdab88ee44cc60b8ded0ea1a1b/tests/sqrt/test-sqrt
curl -fsSL "$base/c30.purged.gz" -o /tmp/c30-repair.purged.gz
python3 -B experiments/polylog_factoring_2026_11_30/check_targeted_dependency_repair.py /tmp/c30-repair.purged.gz
~~~

Choose the smaller run with `--study pilot`. The default also runs the pooled comparison and verifies all support-filtered basis vectors. `--gp` accepts an explicit path to PARI/GP.
