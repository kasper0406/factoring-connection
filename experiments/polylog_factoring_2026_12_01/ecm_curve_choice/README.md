# Can the public composite select a better ECM curve family?

A rule using the composite's small residues and curve-specific Jacobi symbols failed to show a reproducible increase in verified factors per CPU-hour. We ran two separately frozen tests of one elliptic-curve method (ECM) attempt per input. Each used 9,000 fresh balanced semiprimes with 22-, 28- and 34-bit prime factors. A separate 3,000-input test compared the four tied published families on matched isogenous curves.

| Held-out test | Adaptive factors | Fixed per size | Uniform mixture | Adaptive / fixed CPU throughput (95% interval) | Adaptive / mixture CPU throughput (95% interval) |
|---|---:|---:|---:|---:|---:|
| Three Suyama families and exceptional Edwards | 1,729 | 1,737 | 1,721 | 0.986 (0.949–1.025) | 1.007 (0.956–1.060) |
| Four Edwards families tied in the published ranking | 1,769 | 1,708 | 1,761 | 1.011 (0.965–1.061) | 0.988 (0.939–1.040) |

The fixed policy learns a single family per modulus size from training. The mixture picks one of the four uniformly via an independent public hash. The practical question is throughput. On the second panel the adaptive rule found 61 more factors than the trained fixed control and eight more than the mixture. It also consumed 5.013 CPU seconds across the 9,000 attempts, versus 4.892 for fixed and 4.929 for the mixture. In hindsight, the best single family across all three sizes found 1,760 factors in the broad panel and 1,811 in the tied panel. Hindsight results are descriptive.

## Public information and the mathematical limit of this signal

Barbulescu and Shinde rank ECM families using divisibility properties of the group order modulo a prime. Their tables include scores conditional on that prime splitting in a small cyclotomic field. ECM receives the composite N = pq. The repository's earlier ECM average-case study discussed variation with the hidden prime's residue and the difficulty of proving smooth-order exposure. This experiment tests whether the **product's** residue can be used as a selector with no factor information at run time. [Classification](https://doi.org/10.1090/mcom/3697) · [Author's score tables](https://razvanbarbulescu.pages.math.cnrs.fr/ECMfriendly/ECMfriendly.html) · [Earlier repository study](../../../notes/ecmavg_results.md)

Suppose the residues of p and q are independent uniform elements of the unit group modulo m. For every observed unit r and every candidate class u of p, exactly one class of q gives pq = r, namely r/u. Thus the conditional distribution of either factor's residue is still uniform. The average of any score of a *single* prime's class is unchanged, even if the individual scores vary greatly. The authors' online files contain 1,532 labelled rows. We checked the averaging identity for the tabulated splits at 3, 4 and 5. For modulus 5 the three nonidentity classes can be pooled for this check. This count refers to rows in the files. The paper's classification theorem counts 1,525 families under its stated hypotheses.

The product retains information about the pair. For example, modulo four it reveals whether the prime residues are the same or opposite. In a model with conditionally independent single-prime hits and a single final gcd, write h₁ and h₃ for a fixed curve's hit probabilities in the two classes. The probability of *exactly one* hit for opposite residues exceeds that for equal residues by **(h₁ − h₃)²**. To see this, the single-prime terms are the same, while the double-hit probability changes from (h₁² + h₃²)/2 to h₁h₃. For example, 12% versus 8% single-prime hit rates give only a 0.16 percentage-point difference in split probability. This calculation assumes uniform residues and the single-gcd model. The timed experiment runs both native ECM stages with their actual return behavior. The calculation gives no universal bound on other public features, structured inputs, or factoring algorithms.

## Curves and selectors

The broad panel uses ordinary Suyama, Suyama-11, Suyama-9/4 and the exceptional Edwards family X189d. Each has twelve distinct rational curves and an explicit nontorsion starting point. We used the published auxiliary elliptic parametrizations for the two special Suyama families. For X189d, set e = (g − 1/g)/2 on the twisted Edwards curve with a = −1 and d = −e⁴. We found small rational points by searching the equivalent quartic with PARI/GP and checked the Edwards identity and Montgomery conversion exactly. A good-reduction certificate for each starting point shows that multiplying by lcm(1,…,12) is nonzero over at least one prime field, which excludes rational torsion by Mazur's theorem. [Curve constructions, sections 3.4–3.5](https://arxiv.org/abs/1202.4285) · [Family labels, slide 4](https://pari.math.u-bordeaux.fr/Events/PARI2020/talks/razvan.pdf)

The direct follow-up uses **X189d, X192i, X207n and X211m**, the four families listed in Shinde's Example 24.8. For each original X189d curve we followed rational 2-isogenies, transported the starting point, and recovered a rational parameter in each target family's published polynomials. Each match checks that both short Weierstrass coefficients differ by the fourth and sixth powers of the same rational number. Matching j-invariants alone would have admitted a quadratic twist. The 48 curves comprise twelve source curves, 24 degree-two images and twelve degree-four images. The public selector tries a different underlying isogeny class for each candidate family on a given input. A separate aligned control compares the four representatives of the same source curve. All four families have identical entries in each of the authors' four score tables. [Shinde, Example 24.8](https://www.imj-prg.fr/theses/pdf/sudarshan_shinde.pdf#page=120) · [Published family polynomials](https://razvanbarbulescu.pages.math.cnrs.fr/ECMfriendly/GALDATA.sage)

The model proposed public residues and Jacobi symbols offline. A deterministic learner estimates throughput for each family using N modulo 3, 4, 5, 8, 12 or 24, optionally combined with a Jacobi symbol. For X189d the symbol uses g(g−1)(g+1) from the published 8-torsion criterion. For Suyama it uses A²−4, which controls whether the other two roots of x²+Ax+1 split. The tied panel uses the character of each representative's originating curve. Training used 4,800 composites per panel and validation used another 2,400. Validation selected N modulo five alone on the broad panel and N modulo five plus curve characters on the tied panel. Each winner and the associated controls were frozen in a local Git commit before the corresponding holdout. [Protocol](protocol.md) · [Broad model](results/frozen.json) · [Tied model](results/tied-frozen.json)

## Results by hidden factor size

Each row has 3,000 held-out composites. Rates are verified proper divisors per CPU-hour divided by the fixed policy's rate on the same inputs.

| Panel | Prime bits | Adaptive factors | Fixed factors | Throughput ratio | Paired 95% interval |
|---|---:|---:|---:|---:|---:|
| Broad | 22 | 894 | 925 | 0.950 | 0.910–0.991 |
| Broad | 28 | 567 | 548 | 1.027 | 0.949–1.111 |
| Broad | 34 | 268 | 264 | 1.009 | 0.899–1.134 |
| Tied | 22 | 953 | 875 | 1.051 | 0.993–1.116 |
| Tied | 28 | 545 | 571 | 0.934 | 0.845–1.033 |
| Tied | 34 | 271 | 262 | 1.014 | 0.892–1.153 |

The prespecified primary endpoint pools the three equally represented sizes. We resampled moduli within each size 3,000 times, pairing all methods on each draw. The size-specific intervals are descriptive. Training, validation and test use disjoint sets of primes within each panel. Both timed panels and the matched control use distinct composite inputs. Verification independently certifies the synthetic prime factors and reproduces both frozen selectors from the raw training logs. [Broad timings and counts](results/outcome.json) · [Tied timings and counts](results/tied-outcome.json)

In the matched control, **2,977 of 3,000** inputs gave exactly the same factor outcome across all four families, including 1,000/1,000 in the largest size. At good reduction, isogenous curves have the same group order. The order of a transported point can change by a factor dividing the isogeny degree, which was a power of two here. Thus all four representatives have the same odd component of that point's order at good odd primes. The 23 observed disagreements show why testing actual gcd outcomes still matters. This observation concerns the matched curves. The main selector tests rotated the curve indices to allow genuine differences in group order. [Matched outcomes](results/matched.json)

## Interpretation

Neither policy cleared the prespecified throughput criterion. The data admit modest gains and losses on these distributions and show no increasing advantage across the three sizes. All curves came from small public catalogues. These experiments cover one attempt per balanced composite and do not measure large-factor ECM, optimal many-curve schedules, or an NFS exponent. The uniform-marginal identity explains why taking a score conditional on a hidden prime and substituting a residue of the public modulus is unlikely to transfer directly. The explicit isogenies explain the limited extra information in switching among matched members of the top four on these inputs.

## Reproduction

GMP-ECM 7.0.6, libgmp 6.3.0, GCC 14.2, PARI/GP 2.17.2, Python 3.12, gmpy2 2.3.2, python-flint 0.9.0 and NumPy 2.3.5 were used. Each timed process was pinned to one Intel Xeon Platinum 8573C logical CPU. The Python timer includes feature evaluation, catalogue index selection, curve reduction, native parameter initialization, the applicable ECM stages, and divisor verification. A valid factor found during setup counts. Model training, rational catalogue construction and synthetic input generation are one-time or experiment setup costs. The process uses the same native Montgomery arithmetic in every arm, with stage-one bounds 45, 100 and 220 and stage-two bounds ten times larger. No API call is made during factoring.

Set ECM_SRC to the upstream header directory, ECM_LIBDIR to the directory containing the matching libecm.so, and WORK to an empty scratch directory. Run from this directory without a Lucas chain file in the working directory. The included catalogues are sufficient for both panels.

```bash
mkdir -p "$WORK/results"
gcc -O3 -shared -fPIC -I"$ECM_SRC" runner.c -L"$ECM_LIBDIR" -Wl,-rpath,"$ECM_LIBDIR" -lecm -lgmp -o "$WORK/runner.so"
python trial.py "$WORK/runner.so" train "$WORK/train.csv"
python trial.py "$WORK/runner.so" validation "$WORK/validation.csv"
python policy.py "$WORK/train.csv" "$WORK/validation.csv" "$WORK/results/frozen.json"
python confirm.py "$WORK/runner.so" "$WORK/results/frozen.json" "$WORK/test.csv"
python outcome.py "$WORK/test.csv"
python tied.py fit "$WORK/runner.so" "$WORK" "$WORK/results"
python tied.py test "$WORK/runner.so" "$WORK" "$WORK/results"
python outcome.py "$WORK/tied-test.csv"
python verify.py
```

The original locked model files can also be used directly for retiming. Retraining uses measured CPU costs and may choose a different rule on another machine. All original samples are in [compressed CSV files](results/raw). To regenerate the isogeny representatives, run `python isogenies.py GALDATA.sage /path/to/gp` against the authors' linked data (SHA-256 `4f6a8bf8af12a52a4b796b8d2b13dc9e0897f71a10a9401faf6e85378af2359f`). The positive root and coefficient checks in this step are exact. The four TAB files from the authors' page reproduce the [score and nontorsion audit](results/audit.json) via `python audit.py /path/to/tables`. The first twelve solutions printed by [the rational point search](find_points.gp) reproduce the starting Edwards points.
