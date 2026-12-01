# Classical factoring research checkpoint

The objective is a classical factoring algorithm with polynomial bit complexity, or progress toward a general algorithm below the number field sieve scale. The work here establishes stronger oracle reductions, a faster evaluator for one fixed scalar, and barriers for specific representations. The native polynomial-bit-time evaluation step remains open. [Original November 26 roadmap](https://github.com/kasper0406/factoring-connection/blob/9514cbfa013cd9ae3f030044db1dc3fb6bb4a9ed/notes/research_roadmap_nov26.md)

The November 28 literature review traces the scaled quarter bit to 1982 and compares the clipped-count and binomial theorems with their closest published precedents. [Literature findings and open questions](literature-novelty-audit.md)

**What a neighboring integer can remove.** A gcd removes coprime near hits when their candidate product is available. For a dyadic divisor count on a full divisibility period, the complete profile at $n+1$ instead gives an explicit reciprocal-totient conditional mean. A small-prime Euler product computes this average to inverse-polylogarithmic precision for neighbors of size comparable to the squared band edge. Even the optimal nonlinear prediction from every nearby divisibility profile at polylogarithmically many offsets captures a vanishing fraction of the count variance in this model. [Proof, model and exact checks](../polylog_factoring_2026_11_29/neighbor-divisors.md)

**One bounded function on short prime multiples.** For a product of two distinct odd prime powers, deterministic splitting reduces to reading the reciprocal of the fixed-index positive coefficient on $n\ell$ for primes $\ell=O(\log n)$. Each reading takes $O(\log\log n)$ bits and restricts a mixed root to at most four residue classes. The same decoder takes a classical Salié sum with both parameters fixed to one, to absolute error $1/(256\ell^3)$. A nine-dimensional lattice tolerates a quarter of the prime weight in corrupted answers. A 150-bit disclosed-factor control split with 96 of 481 readings corrupted. Large prime multiples allow much coarser multiplicative estimates, with a factor-free forecast whose failure rate on semiprimes has order $1/D$ at distortion $D$. With many prime divisors the fixed coefficient instead encodes #SubsetSum even with all factors supplied; the earlier high-moment decoder's first query also decides Subset Sum. The missing operation at short primes is evaluation from the unfactored modulus. [Short-prime proof and runs](../polylog_factoring_2026_11_29/short-fixed-index.md) · [Large-prime proof and forecast](../polylog_factoring_2026_11_29/fixed-index-prime.md) · [Fixed-input hardness and short-interval prime construction](../polylog_factoring_2026_11_29/prescribed-first-query.md)

**Grouping reciprocal theta values and measuring a nearest root.** The folded polynomial on every Fourier node admits an exact formula through the odd part of Riemann's quadratic Fourier series. A certified evaluator summed a group with a 122-bit number of nodes to 268-bit absolute precision using eight known residue classes. On two prime powers, polynomial-factor multiplicative estimates for a positive Fourier coefficient suffice for a split. For arbitrary inputs, a higher inverse moment tolerates a full modulus bit length of error in its binary logarithm and localizes a mixed root using one known auxiliary prime power. The native reader still searches square-root-sized blocks. At fixed order the unrestricted relative evaluator is NP-hard even on fully factored moduli with many prime divisors. [Reciprocity, grouped algorithm and shifted-sampling bound](../polylog_factoring_2026_11_29/reciprocal-theta.md) · [Precision, hardness and native factoring bounds](../polylog_factoring_2026_11_29/positive-theta-factoring.md)

**One coefficient, two different complexity results.** For a product of two coprime odd prime powers, the gcd of the coefficient of $X$ in the monic folded theta polynomial and the modulus is a proper divisor. On arbitrary odd moduli, a single coarse reading at a chosen monic square index computes an exact #SubsetSum count, even with all factors supplied. On the original two-prime input, an inverse-polynomial improvement over the trivial uniform accuracy suffices for factoring. Independent importance sampling of exact theta nodes needs order $n$ draws for the corresponding root-mean-square accuracy on balanced semiprimes. The missing step is a factor-free two-prime coefficient algorithm. [Coefficient identity, CRT amplification and counting reduction](../polylog_factoring_2026_11_29/fixed-square-coefficient.md) · [Two-prime precision and sampling bound](../polylog_factoring_2026_11_29/two-prime-coefficient.md) · [Binary rank and computable jets](../polylog_factoring_2026_11_29/square-code.md)

**Computing the square-prefix bit from the unfactored input.** Exact rational-tangent counts evaluate the monic prefix in $O(n^{2/3}\operatorname{poly}(\log n))$ bit operations. Every bounded-thickness cover of the half-input parabola by such tangents needs $\Omega(n^{2/3})$ intervals. A shifted Chamberland–Dilcher identity leads to a theta derivative whose Fourier samples are individually accessible by Hiary's algorithm. On balanced semiprimes a single local square-root parity has at most $O(n^{-1/4})$ correlation with the normalized target, sharp on an infinite family. A power saving also holds for arbitrary Boolean rules on up to $(\log n)/(8\log\log n)$ such parities with different coefficients and a common shift. Evaluation of the reduced theta polynomial at small auxiliary orders remains open. [Exact evaluator, bit cost and cover bound](../polylog_factoring_2026_11_29/tangent-square-prefix.md) · [Theta derivative and predictor bound](../polylog_factoring_2026_11_29/winding-square-prefix.md)

**Small rational cutoffs for arbitrary inputs.** Shifted half-interval tests recover the parity of selected prime powers in each squared residue class at a small auxiliary prime. This makes the small-denominator reduction work even when many primes or repeated factors contribute. A lattice decoder returns every selected prime and its exponent with cutoff denominators polynomial in the input bit length, even if a quarter of the auxiliary prime weight is corrupt. Independent batches suffice to factor the original odd modulus. At three auxiliary primes through 359 an even cyclotomic relative class number obstructed the unshifted test and a denominator multiplier of eight repaired it. The original small-order experiment used a scan to evaluate the underlying parities. [Proofs, source comparison and experiments](../polylog_factoring_2026_11_29/rational-square-buckets.md)

**Factoring from a single modular-square parity.** Count the positive half-inputs whose square modulo an odd integer lies between one and a chosen cutoff. If the modulus has at least two distinct prime factors, at least one cutoff in 192 gives an odd count. Bisecting from such a cutoff locates a jump whose gcd gives a proper divisor. The counter needs only parity of a two-coordinate convex parabolic cap. On a semiprime, comparing the counts for a Jacobi-negative multiplier and coefficient one reads an entire prime at dyadic cutoffs or in a linear number of queries at fractions with denominators at most twice the bit length plus two. Complete factorization has an unconditional polynomial-bit reduction to these queries. The original reference implementation scans the half-inputs. [Proofs, literature screen and verification](../polylog_factoring_2026_11_28/half-square-prefix.md)

**Selecting a translated quadratic from the output window.** A rational translation of $x+1/x$ or $x-1/x$ can lift every short factor-bearing witness. With a public modular preimage, one suitably selected denominator can already split a balanced semiprime in polynomial bit time. At height $H$ of order $n^{1/4}$ the denominator scale $nH$ is sharp for constant success on independent uniform source and target residues. The Dirichlet prime-character bound supplies squarefree candidate denominators formed by taking one small prime per public interval. Sampling these products mixes too well to favor a hidden prime. On 44 native semiprimes none of 12,659 shifts chosen from the public congruence lattices had a lifting witness. Two small inputs missed by the earlier finite-edge comparator split through gcds outside the original witness promise. [Proofs, distinct-prime construction and tests](translated-trace-windows.md)

**Recovering a factor from one nonlinear image.** A genuine quadratic transfer between two public residues can be inverted in polynomial bit time when a single hidden-prime witness maps into a known square-root-product window after the prescribed normalization. The proof uses a sharp resultant multiple, univariate real root isolation and the earlier rational-window decoder. Cancellation beyond the prescribed prime power divides a computable residual when the primitive output retains the other-prime congruence. A known squarefree residual with polynomially many divisors can be handled regardless of magnitude. At $500131$ this recovered a factor through extra content $23$. The older finite-edge search also split that input. On 32 larger semiprimes all 480 tested map/window pairs had factor-bearing output, yet none of the 2,409 local output incidences lifted to a rational input. Selecting a guaranteed liftable output for those fixed maps remains open. [Proofs, quadratic classification and matched tests](shanks-transfer-preimages.md)

**Locating a witness inside a cubic class.** Each determinant layer has an exact rational congruence for a dividing position. A polynomial-bit decoder recovers a witness when the width times the denominator bound is of order $n^{1/4}$. Two distinct witnesses, one at each hidden prime, admit a certified quadratic search at product $n^{1/3}$ when the public coefficient lattice passes an enumeration test. At the square-root phase a local witness forces a second one, but the same identity puts the quadratic candidates in a dense Fermat–Lehman pencil. On 24 native semiprimes both tested centers gave certified existence at the larger $O(\sqrt n)$ product scale and zero splits in the smaller windows. [Formulas, proofs, primary sources and checks](shanks-rational-windows.md)

**Selecting a certified factor-bearing edge.** Sample a split prime of size $n^4$ and compute the least ideal in the inverse class of any one of its three roots. At most $n^{1+o(1)}$ integer moduli in the dyadic interval can obstruct the binary-generator argument. The Dirichlet GRH prime supply makes the exceptional proportion at most $n^{-3+o(1)}$ among the split primes. Outside it every minimum yields a long finite edge with a unit slope, certifying a factor-bearing interior without knowing a divisor. A planar search and three small lattice reductions certified both the exact minimum and a factor-bearing edge on a 1023-bit test input. Coppersmith windows cover $O(n^{1/4})$ positions each in polynomial bit time. On six 32-bit inputs the large-prime construction certified all six edges and the endpoint and midpoint windows split none. The missing operation is locating a dividing position. [Exceptional-class theorem and prime sampler](shanks-exceptional-classes.md) · [Window decoder, fixed-index bound and experiments](shanks-edge-localization.md)

**Comparing two elements of a cubic ideal.** The three normalized determinants with a fixed first element fill an explicit two-dimensional lattice. A polynomial-bit-time search of its vertices factors three semiprimes missed by the previous 25-class scan, including an example where both compared element norms are units. Uniform class selection, even allowing every relative minimum and every planar vertex, succeeds on balanced semiprimes with probability at most $n^{-1/2+o(1)}$. Testing every point on every finite edge still gives at most $n^{-1/4+o(1)}$ success under uniform class selection. The first auxiliary class split one of six fresh 26-bit inputs and zero of six at 32 bits. Selecting an exceptional class from the input remains open. [Identity and algorithm](shanks-determinant-flags.md) · [Counting proof](shanks-determinant-count.md) · [Inputs, controls and certificate](shanks-determinant-experiment.md)

**Exact least ideal norm.** Any supplied invertible ideal class in a Shanks power order now has a deterministic polynomial-bit-time algorithm for its least integral index, with an ideal attaining it. Every archimedean relative minimum of a class given by a fixed polynomial formula is locally aligned at all sufficiently large nonexceptional factors of $N$. This uses one-parameter Presburger counting and a local lifting argument. An auxiliary ideal raised to a growing exponent escapes that theorem and has produced direct small factoring examples. Uniform class sampling followed by even a full relative-minimum scan succeeds on balanced semiprimes with probability at most $N^{-1/2+o(1)}$. A scalable class-selection rule remains open. [Minimization, sources and experiment](shanks-class-minima.md) · [Counting bounds](shanks-class-sampling.md)

**Finding two small ideals in an explicit class decomposition.** From $N$ alone one can construct an ideal class of order five in a cubic order. Finding any decomposition into two classes each containing an integral ideal of index $<N$ is deterministically equivalent to finding a proper factor. A polynomial-time lattice algorithm recovers the small ideal from either supplied class representative, even of index coprime to $N$. For $N>4096$ the 25 classes generated by the target and its conjugates contain only products of the three known ideals throughout the decoder’s range. On balanced semiprimes, a uniform class succeeds with probability at most $N^{-17/2+o(1)}$. The missing step is generating a suitable class from the public input. [Reduction, literature and tests](shanks-short-class-summands.md) · [Decoder](shanks_small_class_ideals.py)

**A promised cubic norm equation.** Complete integer factoring reduces in randomized polynomial bit time to finding one rational element of a prescribed norm in a Shanks cubic field. Every query is soluble. A prime sampled in a cube coset fixes the possible ramified-place obstructions without revealing the private root. Any returned norm witness exposes a factor with probability at least $2/3$ on a semiprime. Conversely, the known bounded-degree split-algebra algorithm solves the norm search with a factoring oracle. Two parts now have input-only implementations: small integral norms can be searched forward and backward across the family, and principality can be tested at any index when an ideal basis is supplied. The gap is constructing a suitable fractional ideal from the target alone. OpenAI's function-field norm solver constructs local matrix models using roots in residue fields of known characteristic; a strict integer overorder already yields a root or factor here. [Promised reduction and source comparison](promised-cubic-norms.md) · [Integral norm and ideal algorithms](shanks-small-integral-norms.md) · [Overorder and power-substitution tests](cubic-partial-orders.md)

**Small roots of unity.** For an arbitrary positive integer $n>1$, constant-RMS-accuracy values of $\log|\Phi_n|$ at conjugates of prime order $O(\log n)$ recover the exact Jordan totient $J_2(n)$ and give an expected polynomial-time factorization. Ng and Toma's inverse $L$-moment gives the required unconditional stability. For distinct-prime semiprimes, a deterministic reduction uses only $O(\log n)$ constant-gap binary comparisons, all chosen in advance. Computing these bits from the index remains open. The ordinary Jacobi polynomial admits a deterministic family-average approximation at rational angles. Fixed-degree combinations across polylogarithmically bounded prime orders cannot reproduce a required seventh-root distinction on two matched families. [Proofs, bit bounds and checks](cyclotomic-small-roots.md) · [Public Jacobi series and limits](fekete-rational-points.md)

A weaker semiprime evaluator would suffice. At auxiliary prime orders around $Y\asymp(\log n)/\epsilon^2$, a bounded score with mean absolute correlation $\epsilon$ against the cyclotomic denominator minus 4 deterministically gives the factors. The signs may differ between orders. Fourier coefficients give weights to possible residues of $(p+q)^2$, and a weighted CRT lattice recovers the integer. Any score whose entries use a fixed number of adaptive small-residue queries reaches the required scale on a negligible fraction of balanced prime pairs. A planted-score test exercised the entire decoder. [Proof, screens and test](cyclotomic-score-decoding.md)

**Interval densities.** On $N=pq$ for distinct odd primes, consider the fraction of length-$k$ intervals in the ordinary coefficients of $\Phi_N$ that contain an odd number of nonzero entries. An additive $0.001$ estimate at $O(\log N)$ requested widths deterministically yields a factor. Coppersmith's theorem allows every width to be at most $\sqrt N$, or $\sqrt N/(\log N)^C$ for any fixed $C$. The exact count can be evaluated with the two factors supplied. Computing the fraction from $N,k$ remains open. [Proof, known precedents and exact reference evaluator](cyclotomic-interval-density.md) · [Earlier Fourier isolation](cyclic-parity-moment.md)

The squared norm of the signed window polynomial gives the interval target to within $k/N$. On the circle or any translated $N$-grid, almost all of this norm lies at angles where a bounded scan of gcds finds a factor. An efficient importance proposal with polynomial relative second moment would already factor the input. A deterministic polynomial-time calculation from $N$ evaluates a log-magnitude difference of growing order. A fixed adjacent log ratio at precision $N^{-3/2}$ would suffice for a split. [Energy, quadrature and sampler bounds](cyclotomic-energy-sampling.md) · [Native local calculation and its precision gap](cyclotomic-local-log.md) · [Jacobi probes, Weil bounds and prior work](cyclotomic-fekete-probes.md)

On $N=pq$, the difference between the padded even-parity bit and its public forecast $d/N$, extended with the appropriate sign to all residues, splits exactly into two functions of periods $p$ and $q$. Every nonzero Fourier component of this difference identifies a factor by gcd. A bounded public score that correlates with the difference on the actual padding primes would suffice. Two square-residue tests showed no replicated excess on 48 further semiprimes. Smoothly varying exact-square searches have a separate coverage bound. [Two-period identity and decoding criterion](padded-quarter-factor-periods.md) · [Square tests](padded-square-discrepancy.md) · [Coverage theorem](padded-multiplier-variation.md)

The Jacobi-weighted analogue of the RH Fourier path has a public three-dimensional evaluation. For every depth the residual is at most $2(p+q-2)/(N-1)$ on semiprimes. The same argument covers the padding modulus and isolates four sample averages for a middle block of permutations and masks. [Proof and small-modulus checks](jacobi-fourier-paths.md)

Factoring a semiprime reduces to a fixed first-quarter question on products with one auxiliary prime. For the count excluding the root 1, always predicting odd is correct about 75% of the time on balanced inputs. An inverse-polynomial improvement over the actual baseline for a given input suffices to split it. Four public feature families tested on 42 held-out moduli produced no reproducible gain. [Prediction margin](fixed-quarter-prime-padding.md#beating-the-public-prediction-suffices) · [Held-out results](padded-quarter-predictors.md) · [Exact arithmetic characterization of exceptions](padded-quarter-odd-multiples.md) · [Research tracker](literature-novelty-audit.md#follow-up-results-and-reopening-conditions)

## Which clipped comparisons are worth evaluating?

| Input and guarantee | Result | Consequence for the search |
| --- | --- | --- |
| Every prescribed comparison on arbitrary odd moduli | Two nonadaptive one-sided queries decide Subset Sum under a deterministic polynomial-time reduction, even with the complete prime-power factorization supplied. Both answers are on promised sides of the original thresholds. The numerical version also recovers the subset count. | A deterministic all-query polynomial-time evaluator implies $\mathrm P=\mathrm{NP}$, and a bounded-error one implies $\mathrm{NP}\subseteq\mathrm{BPP}$. The hard construction chooses its scale, offset, width and upper digits. The factoring reduction only needs sufficiently accurate upper-digit answers on enough trials that isolate a mixed root. [Proof, parameters and checks](clipped-gap-subset-hardness.md) |
| $N=pq$ for distinct odd primes | The one-sided comparison and finding a factor reduce to each other in deterministic polynomial bit time. A Kloosterman estimate bounds the contribution from every nonstationary row in aggregate, uniformly over all windows and shifts. | With $c=1$ the lower half contains one mixed root. Find a shift and polarity that detects it, then bisect. Only $O(\log N)$ oracle calls are needed. Computing those path decisions from the unfactored product remains open. [Cancellation, bisection and reverse evaluator](clipped-gap-kloosterman.md) |
| Known prime factorization with boundedly many distinct primes, allowing arbitrary exponents | A sampler weighted by the gcd of each lower block gives a bounded-error polynomial-bit comparison on every allowed query. It also works whenever the stated normalization is polynomial in the bit length. | This gives a reference evaluator for repeated-prime fixtures. Drawing even approximately from the same proposal on an unfactored input already produces a split with constant probability for any fixed total variation error below $4/9$. [Sampling law, cost and checks](clipped-gap-sampling.md) |

## Which positive results does the cubic search actually reach?

The older reductions already tell us how to turn several kinds of information into factors. The table records which information the latest constructions supply from $N$, where each obstruction applies, and what would justify another attempt. The general benchmark is a polynomial number of one-sided count comparisons on a clipped modular hyperbola. Another benchmark uses exact parity only on translated **unscaled** half-windows. The hardness proof for arbitrary affine half-windows allows a growing number of known prime-power factors and independently chosen scales across the CRT components. Its construction concerns exact affine counts. The new subset reduction above addresses the original one-sided comparison directly. [General count reduction](single-quadratic-count.md) · [Fixed-window bisection](fixed-window-split.md) · [Hardness proof on main](https://github.com/kasper0406/factoring-connection/blob/b7d4efd1d06584a99f4ed20a5e977db3929353bf/experiments/polylog_factoring_2026_11_27/affine-root-hardness.md) · [Positive-results catalogue](../../APPROACHES.md#3-positive-results) · [Model assumptions behind the broader barriers](../../BARRIERS.md)

| Existing sufficient condition | What the new work supplies | When to reopen |
| --- | --- | --- |
| An explicit mixed square root of 1 immediately gives a gcd. | A public cubic Jacobi character certifies unequal *hidden* local powers for $N=2\bmod3$. An actual mixed cubic root converts to the old square root in constant ring operations. The single Euler power has the same success probability on every character class. Scanning successive cubes converts the mark to a factor under an explicit order promise. | Exhibit an input-only operation that constructs the mixed endpoint with inverse-polynomial probability on ordinary inputs. Further multiplicative combinations chosen only from the marks obey the proved cofactor bound. [Public mark](eisenstein-torus-labels.md) · [Exact probabilities, scope and conversion](marked-torus-ladder.md) |
| A predictor with inverse-polynomial advantage for the scaled quarter-window bit gives a classical factoring algorithm on two-prime inputs. | For balanced semiprimes, an arbitrary bounded function of $J$ shifted cubic readings has negligible advantage when $3^J\le N^{1-\epsilon}$ for fixed $\epsilon>0$. The proof controls the actual unit frequency in the positive reduction. It also excludes polynomial-size trees that choose each shift from earlier labels alone. A separate estimate bounds total Fourier mass on nonzero multiples of a hidden prime for smaller menus. | Supply a predictor using information outside this menu, or an efficient explicit readout with proved advantage in the longer-menu regime. Injectivity of long signatures alone gives no efficient readout. [Quarter-window reduction](quarter-fourier.md) · [Fourier bounds and exact hypotheses](cubic-jacobi-fourier-axes.md) |
| A dependency among smooth witnessed relations yields a mixed root with constant probability. | For every sufficiently large balanced $N=pq$, independent uniform Shanks seeds give a rigorous expected $L_N[1/2,\sqrt2+o(1)]$ algorithm using batch smoothness tests and sparse elimination. This matches the Dixon-style random-squares bound. The rigorous Lenstra–Pomerance class-group bound has the better constant $1$. | Change the supply of independent informative witnesses. Uniform marginals, exact multiplicative recombinations, and a bounded number of large primes have explicit limits. A predetermined seed already succeeds on a sparse family that also factors by square roots. [Smooth-row law and limits](shanks-smooth-batch.md) · [Special family and coverage bound](shanks-mixed-slopes.md) · [Lenstra–Pomerance](https://math.dartmouth.edu/~carlp/PDF/paper85.pdf) |
| Two supplied binomial-derived bit streams give polynomial-time recovery on a density-one set of balanced inputs. | The public cubic mark supplies a comparison of cubic powers. No identity here turns it into the two bit streams. Fixed unweighted binomial folds have worst-case counterexamples, and coarse product-based phase predictors have separate average-case bounds. | Give a native reading at the missing bit levels, with the error and input distribution needed by the decoder. [Two-stream reduction](fixed-binomial-streams.md) · [Fixed-fold counterexamples](fixed-cyclic-folds.md) · [Coarse predictor bound](quantized-tangent-transport.md) |

In the catalogue's terms the order calculation extends **P-8**, the exact leak probabilities for primality tests, and encounters the order-coincidence limitation **W-13**. The earlier reciprocity theorem RA covers fixed numerators. Allowing the numerator to move with the input and sample is exactly what makes the public character possible here. For smooth relations, the specific uniform-seed counting bound above applies directly. The broader $L[1/3]$ valuation-probe theorem requires explicit assumptions about conditional smoothness, relation quotas and credited work. [P-8 and W-13](../../notes/primality_analysis.md) · [Theorem RA and its scope](../../notes/newfamily_results.md) · [Valuation-probe assumptions](../../notes/lowerbound_results.md)

For general inputs, an evaluator that works sufficiently often on the randomized reduction's actual trials remains a candidate. For two-prime inputs, either the restricted comparison path above or a proved prediction advantage on the specific quarter-window bit suffices. Another smooth-row timing benchmark, a decoder supplied with the answers, or the three-valued cubic mark by itself would repeat a completed step. [Independent gap audit on main](https://github.com/kasper0406/factoring-connection/blob/b7d4efd1d06584a99f4ed20a5e977db3929353bf/experiments/polylog_factoring_2026_11_27/single-quadratic-audit.md) · [Sufficient conditions and the scope of sampling models](../../notes/suffmap_results.md)

## Which binomial readings can we forecast from the unfactored product?

For primes in the same dyadic size range, a cosine of $\sqrt N$ predicts the upper AND bits of the two factors measurably better than a constant probability. The stronger public benchmark integrates candidate pairs along $xy=N$ with their size-dependent prime densities. At period $D=R/16$ and multiplier 1, the respective squared-error gains on 20,000 seeded pairs were 0.00293 and 0.00645. Both use $N$ alone on this input distribution. The theorem explains the cosine's gain from size information. Its residual against the hyperbola forecast has negligible correlation even for nonlinear bounded-variation scores augmented by a predetermined small modulus. [Square-root score](upper-bit-square-root-phase.md) · [Hyperbola benchmark and precise hypotheses](hyperbola-bit-forecast.md)

| What we tried | Result and reason to move on |
| --- | --- |
| Use the real product curve to predict more bit levels | At $\lambda=hR/D$ the best mean-squared gain in the stated class is $\Theta(\log(\lambda)/\lambda)$ as $\lambda$ grows. The best YES/NO accuracy gain over always answering NO is asymptotic to $\log(\lambda)/(24\lambda^2)$ under the specified sampling and variation assumptions. A fast evaluator handles the latter with a number of Fourier modes independent of $\lambda$ at fixed scaled tolerance. [Gain bound](hyperbola-bit-forecast.md) · [Fast evaluator and cost](fast-hyperbola-forecast.md) · [Optimal hard decisions in the size model](hyperbola-hard-decisions.md) |
| Combine coarse square-root phases with the whole low product word | For the specified phase menus, any combiner achieves at most $3/4+o(1)$ mean accuracy on the specified middle block. Predicting zero already attains this. Two supplied streams still give small typical lists for every fixed odd modular product, averaged over its modular factorizations. [Transport bound](quantized-tangent-transport.md) · [Uniform modular-product theorem](fixed-product-and-blocks.md) |
| Distinguish the next dyadic lift from Frobenius information | For generic lifts, any fixed finite menu of polynomial splitting patterns has the same limiting distribution for both. An input-dependent oriented value would go outside this obstruction. [Scope, exceptional residues and checks](frobenius-dyadic-bits.md) |
| Keep the roots when combining cubic certificates | Of 135 seed cases previously marked as trivial fields, 90 actually split by gcd. For one uniform seed the probability of this shortest-lift event is $\Theta(N^{-2/3})$ on balanced inputs. A nontrivial conductor-$C$ relation produces a single witnessed parameter of norm at most $9C$. Correlated, informative seed selection remains open. [Extraction and exact costs](shanks-witness-fusion.md) |

## What the Fourier results rule out, and what would move the search forward

Shor coherently computes $a^x\bmod N$. Conditioning on a modular value gives a progression of exponents with the unknown order as its spacing. If the order $r$ divides the Fourier-register size $Q$, the $r$ indices $jQ/r$ carry probability $1/r$ each. With the usual power-of-two register, nearby frequencies suffice for continued fractions. The measurement gives one sample from the distribution. The October audit already studied this precise classical question, and the November work tested a different Fourier signal on additive residues. [Shor](https://arxiv.org/abs/quant-ph/9508027) · [Classical period-finding audit, §1](../../notes/periodfind_results.md#0-verdict-plain-language) · [Sufficient conditions for factoring](../../notes/suffmap_results.md)

| Proposed operation | What is established | When it is worth reopening |
| --- | --- | --- |
| Find a large individual Fourier coefficient of a scalar function of $a^x$ | The transfer identity requires correlation with a multiplicative character of sufficient order. The proved bounds cover named scalar observables, including short additive Fourier expansions on long orbits. A separate theorem covers CRT-local decision trees with fixed leaf outputs and exempts common local orders. Generic black-box order-finding bounds have a different input model. | Exhibit an observable computable from the integer $N$ with a quantitatively large, noncancelling coefficient at an informative order. [Exact statements, §6](../../notes/periodfind_results.md#6-barrier-statement) · [Cleve's oracle lower bound](https://arxiv.org/abs/quant-ph/9911124) |
| Sample a union of individually small factor-revealing frequencies | For the nonunit mask, an ideal spectral draw yields a factor with probability tending to one. The sampler remains missing. Even the uniform distribution approximates the spectral probability of **every ordinary interval** within $(p+q-2)/N$. The normalized nonunit input state is itself factor-revealing. | Give a public procedure to sample, to estimate conditional child probabilities at the needed scales, or to resolve the specified small change in a prefix probability. [Exact interval error and prefix criterion](nonunit-fourier-sampling.md) |
| Recover factors from a dense mixed-root signal | A predictor with inverse-polynomial advantage at random unit scales suffices via classical Fourier recovery. The decoder has already recovered factors in controlled experiments with supplied signals. | Demonstrate the advantage using only the unfactored input and public scales, with the cost of producing it included. [Quarter-window reduction and controls](quarter-fourier.md) |
| Recognize divisors with complex analysis | The Poisson kernel has a proved pointwise gap. A direct contour shift crosses order $\sqrt N$ poles in a balanced window. | Bound the cost and absolute error of a collective interval evaluation. [Kernel and scope of the contour result](analytic-divisor-window.md) |

## Current direction: evaluating fixed central-binomial questions

Two fixed multipliers now suffice for a density-one set of balanced prime pairs. The measured quantity is a pair of public-index binomial divisibility bits per level. Given the readings, a polynomial-time search generates the low factor residues through full factor depth and tests one integer per final residue. An elementary proof allows a predetermined sparse second stream, or small locally distributed errors when both streams are read. Computing informative readings from $N$ is the target. [Full-depth decoder and input distribution](fixed-binomial-streams.md) · [Carry proof and worst-case example](two-fixed-and-streams.md) · [Sparse readings](sparse-fixed-multipliers.md) · [Error tolerance](noisy-fixed-streams.md)

| Other tests of candidate generation | Result and scope |
| --- | --- |
| Update the next binomial from all earlier residues | Infinite balanced input families have identical earlier residues and fixed auxiliary congruences but opposite next answers. Exact rational duplication with finitely many scalar auxiliaries has a separate obstruction. [Proofs and checks](binomial-interscale-obstructions.md) |
| Combine public quadratic sieve conditions before listing candidates | A two-list split searched 23,040 allowed classes via 192 and 120 entries on a 40-bit input. The ordinary Harvey–Hittmeir baseline remained competitive before charging for collection. The quadratic exclusion principle is classical. [Batch method, baseline and Legendre attribution](character-wheel-batch.md) |
| Test both proposed factors on each Jacobi row | Five public rows isolated the true smaller prime in the 32-bit fixture. The search still scanned the interval, and identical per-row histograms can hide distinct joint survivor counts. [Proof and block example](paired-factor-jacobi.md) |
| Combine cubic-field splitting certificates | Integer gcds and linear algebra cancel conductor 37 from two fields, leaving conductor 7 on two inputs. In the independent-seed model a polylogarithmic batch almost always has private large ramification. Correlated seed families remain open. [Conductor reduction and precise sampling model](shanks-conductor-relations.md) |


**A shortlist is the output a sieve can give the factor search.** One public sieve uses unfinished continued-fraction relations. At one 64-bit input it needed 2,465 continued-fraction steps to find two independent character constraints. Of 192 unit classes modulo 840, 48 survived. The 80-bit cohort produced no independent rows within the same per-input budget rule. The ledger charges both the work to generate the surviving classes and the work to search them. A separate Jacobi sieve isolated the two prime factors after 18 tests in a 32-bit example. Listing them still required scanning 19,291 odd nonsquare candidates, so it illustrates the difference between testing membership and generating survivors. [Implementation costs and coverage](cfrac-character-rows.md) · [Direct sieve and scan](public-factor-jacobi-sieve.md)

| Recent test | What it established |
| --- | --- |
| Count the uncertainty when fixed singleton answers are supplied | On typical balanced prime pairs the low product and $k$ shared AND bits leave $2^{(1-H_2(1/4)+o(1))k}$ compatible residues, matching the entropy lower bound. At $k\approx(\log_2N)/4$ deterministic enumeration and completion cost $N^{0.047181+o(1)}$ after the reports are supplied. A decoder accepting arbitrary reports quantifies how errors affect the cost. [Sharp count](shared-and-fiber-entropy.md) · [Imperfect reports](scored-shared-bits.md) · [Erasures and one-sided readings](noisy-singleton-lists.md) |
| Produce a shortlist with higher-order residue conditions | Ordinary $2^h$-th power certificates for squarefree $D$ with an odd prime divisor exclude at most one quadratic sign. Cyclic trace certificates can restrict each prime to two classes, but short fixed trace menus miss almost every balanced input. A cubic construction in the opposite direction gives splitting certificates from $N$ itself, with conductor size controlling their value. [Power roots and cyclic traces](power-and-trace-classes.md) · [Shanks cubic seeds](shanks-split-seeds.md) · [Cyclic fields of arbitrary odd prime degree](cyclic-kummer-certificates.md) |
| Transfer a small integer carry into candidate factor suffixes | Factor or square-test a small signed word of $N$ and complete each resulting residue. The method factors planted inputs from $N$ alone. The proved coverage of the polynomial case tends to zero on random balanced prime pairs. [Signed-word reduction and controls](cofactor-short-products.md) |

**What changed.** The earlier BuildBit experiment recovered a factor for one family of prime residues. We can now choose $t$ from $N$ and the answers so far so that the single bit $N\mid\binom{2t}{t}$ distinguishes two possible lifts of the hidden prime residues. Kummer's carry rule connects this public question to the next binary digits. All balanced distinct odd semiprimes take $O(\log N)$ such questions. Dropping balance gives $O(\log^2 N)$ questions. Direct integer binomials verified the decoder on 1,104 small semiprimes. The query count assumes the bit is supplied. [Adaptive reduction and earlier family](adaptive-binomial-lift.md)

| What we tried | What it settles | What would advance the search |
| --- | --- | --- |
| Choose a fresh binomial after each answer | On balanced inputs only a bounded number of unordered pairs of factor prefixes survive each round. | Compute the answer on the actual adaptive indices from $N$ and the prefixes already learned, with polynomial bit cost. [Construction](adaptive-binomial-lift.md) |
| Screen fixed dyadic bit masks using residues, size and integer division | Even $v=\lfloor N/u\rfloor$, balance and $uv\equiv N\bmod P$ together permit both locally possible answers through $P\le N^{1/4-\delta}$ for each fixed $\delta>0$. Witnesses are per question. | A deduction using the exact remainder or additional arithmetic information would go beyond these screens. [Residue and size tests](cofactor-bit-completions.md) · [Simultaneous floor check](cofactor-tangent-lifts.md) |
| Batch exact divisibility checks over candidates with specified bits | Product batching handles scattered free bits. A lattice absorbs a contiguous window of free bits, sometimes yielding a polynomial-time answer for the specified mask. | Produce similarly structured, distinguishing queries on general inputs, or lower the evaluation cost for unrestricted patterns. The large fixture used masks chosen with knowledge of its factors. [Bounds and controls](submask-batch.md) |
| Supply only a shortlist of possible residues | If the smaller prime lies in one of $S$ supplied classes modulo $m=2^k$, a shared Harvey–Hittmeir search costs $\widetilde O(S+\min\{N^{1/5}(S/m)^{3/5},N^{1/4}S/m\})$. | Obtain a list cheaply enough from $N$ that its construction and completion together beat the existing methods. [Deterministic list bound and prior work](hh-residue-lists.md) |
| Use only the fixed singleton answers | These give $p\mathbin{\&}q$. A true prefix branches only where the two prime bits differ. Given the lowest $(\log_2 N)/4$ AND bits, the deterministic work is $N^{1/8+o(1)}$ on almost all pairs of primes drawn from the same dyadic interval. This includes building the list. | A way to obtain useful shared-bit information directly from $N$ would make this a factoring algorithm with the cost of obtaining that information included. [Proof and checks](hh-residue-lists.md#what-the-fixed-singleton-binomials-buy-without-answering-pair-queries) |

The native target can be narrower still. Supply $N$ and a hypothesized unordered pair modulo $2^j$. If this is the actual pair of factor residues, the procedure must choose its correct lift. On a false hypothesis either answer is acceptable when applying the procedure separately to each state. Each balanced state has at most one retained child after the initial rounds. Once $j=\tfrac14\log_2 N+O(1)$, the existing Coppersmith routine completes the factor from the remaining residue candidates. The fixed dyadic mask results concern a different menu from the shifted adaptive indices.

Two shortcuts for the next adaptive question have been checked. Optimizing the allowed binomial index still leaves it greater than $N/6-1$ on an explicit family. Small shifts preserve the answer throughout a provable interval. Using a short real interval for $p+q$ to eliminate a child by full dyadic feasibility already supplies enough information for constant-many affine lattice windows from its parent. A signed Fermat sieve benefits on rare inputs; its success fraction tends to zero at polynomial budgets on the balanced sample. [Multiplier and shift analysis](binomial-transition-windows.md) · [Factor-sum bounds and controls](cofactor-sum-lifts.md)

## Working ledger for the quarter-parity evaluator

**Current factoring target.** Given an unfactored odd input with at least two distinct prime factors, select an occupied child along one descent to a short interval containing a mixed root of $x^2=1\bmod N$. The certified local algorithm can finish from a square-root-scale interval. A public polynomial-time guide remains open.

**A fixed binomial menu distinguishes every prime divisor.** On balanced $N=pq$, the ratio $\lfloor N/2^j\rfloor!/\lfloor N/2^{j+1}\rfloor!^2$ is divisible by $p$ exactly when bit $j$ of $q$ is one. Even yes/no tests of whole-$N$ divisibility of products of at most two ratios recover a factor in $O(\log N)$ calls. Larger subset products recover the largest prime of any odd input, including repeated prime powers. Computing a useful answer in polynomial bit time remains the open step. Known Wilson, Gauss and short-period $q$-factorial identities do not supply it. [Bit law and prior work](cofactor-bit-binomials.md) · [Boolean reconstruction](cofactor-zero-queries.md) · [Full-product audit](collective-norm-product.md)

**Complex analysis gives another precise reading of the same distinction.** For a short character with opposite signs at the two primes, the cubic unit-period moment recovers the split prime. The lower three moments vanish. On the imaginary axis a normalized induced $L$-value measures a sine of half the log ratio of the factors. Constant-error samples suffice at quarter-power heights, but the available input-only evaluation traverses the long period. [Exact moments and Fourier support](induced-character-moments.md) · [Accuracy and decoding cost](induced-euler-phase.md)

**Current quadratic-norm direction.** A public mixed Jacobi symbol makes exactly one hidden prime capable of dividing a primitive value $k^2+Aj^2$. The search is for a cheap computation over many candidate pairs. Multiplying all ideal norms gives the split prime by a gcd, but a simple character-filtered factorial already returns that same prime. For fixed $A$ its known batch evaluation costs $N^{1/4+o(1)}$. A faster collective evaluation or a productive subset selected from $N$ would change the result. [Full-product test and residue-filter bound](collective-norm-product.md)

**A supplied large residue can expose the factor in polynomial time.** For balanced semiprimes, a mark modulo prime $\ell$ puts the hidden binary slope on one lattice line. Testing that line takes $(1+N^{1/4}/\sqrt\ell)\operatorname{poly}(x+1,\log N,\log\ell)$ expected bit operations. On a 255-bit input a planted 130-bit mark yielded a factor with one shortest-direction gcd. At the same modulus a locally admissible control gave no point. For fixed short $x$, only $\operatorname{poly}(x+1)$ lines among $\ell+1$ can even give an incidental factor in the bounded norm search. The open step is to locate a productive line from $N$ or process many lines jointly. [Proof, search cost and line count](marked-conic-slopes.md)

**Both auxiliary factorizations can now accompany each sphere query.** Generate the two Gaussian coordinates with their factorizations and keep a prime value of $B^2+N^2t^2$. The expected preprocessing cost is polynomial for short mixed $x$ on almost all balanced inputs using published bounds, and on every input with that $x$ using the October 2026 zero-gap preprint. At $N=77$ two locally admissible residues at the same fully factored modulus and squared radius give one point and zero points. Deciding which residue is occupied remains the factoring step. [Sampler, prior attempts and exact pair](factored-coordinate-packing.md) · [Smaller prime-conductor experiments](fully-factored-packing.md) · [Two-prime Hecke count](factored-ternary-hecke.md)

**Which approaches would repeat earlier work?** The complex Poisson kernel already detects divisors, and direct contour evaluation crosses order $\sqrt N$ poles. Quaternion descent of the packed sphere now yields a binary norm of size $4AN^2$ whose witness has exactly the original factor-revealing gcd. A rational plane containing a useful point of the near-square packing likewise gives a factor from its normal. Reopen these routes for a faster method to locate a witness or evaluate a specific class. Pooling polynomial evaluations across rows improves the native binary norm search while retaining a power of $N$ for short $x$. [Complex window and cost](analytic-divisor-window.md) · [Quaternion identity](packed-quaternion-collapse.md) · [Plane test](packed-plane-sections.md) · [Native norm search](pooled-conic-batch.md)

**Two shortcuts tested.** On the original near-square sphere, only six ideal classes return to a packed frame. All four useful ones display the hidden split prime in their reduced leading coefficient. The finite rotation-group exponent failed to force a return at $N=77$. Separately, a supplied qualifying first coordinate $x\asymp N^{1/4}$ gives a native deterministic $N^{1/8+o(1)}$ factoring algorithm on balanced inputs. The fraction of balanced prime pairs admitting any qualifying coordinate that large tends to zero. [Class-action test](packed-sphere-class-action.md) · [Rotation denominator gap](packed-point-rotations.md) · [Batched algorithm and coverage proof](large-conic-batch.md)

**Which three-square classes contain an integer point?** October already investigated theta differences at level 11 and coefficients of a fixed cusp form. Here the modulus grows with the input. The 48 factor-revealing frames below can be read from yes/no answers on one sphere. Even parity suffices. All candidate classes pass every local test. For any fixed test modulus they also have exactly the same spinor-genus average. Kane and Kim's decomposition locates their differences entirely in the cusp forms orthogonal to unary theta series. At $N=77$, two explicit classes at the same modulus have respective counts one and zero. Reopen this direction for a way to distinguish individual classes efficiently. Further genus averages and CRT decoders leave that step open. [October fixed-form investigation](../../notes/cuspcoef_results.md) · [Decision reduction and prior literature](packed-ternary-decision.md) · [Spinor-genus proof and explicit pair](ternary-coset-spinor-genus.md) · [Signed-coordinate decoder](packed-ternary-linear.md)

**What we can compute from the input.** A short Jacobi scan found a usable first vector parameter by $x=12$ on all 1,024 balanced test inputs. A quadratic-large-sieve bound proves a polylogarithmic cutoff suffices for almost all balanced pairs. Rational rotations from a public frame to one of the 48 already have a hidden prime in the denominator. A separate parity evaluator decides mirror-symmetric classes immediately, then scans a single coordinate in the other cases. Across 11,858 test queries it cut the candidate square tests from 116,555 to 18,666. The remaining bound still grows as a power of $N$. [Short-parameter theorem](short-jacobi-grams.md) · [Fixed first vectors](short-first-vector.md) · [Rotation denominator](ternary-frame-rotations.md) · [Parity algorithm and measurements](native-ternary-parity.md) · [Quartic traces and the fixed modular form at $x=1$](ternary-frame-moments.md)

**A three-dimensional problem with 48 factor-revealing answers out of 72.** For any product $N$ of distinct odd primes, choose $x$ from $N$ alone with Jacobi symbol $(-(x^2+1)/N)=-1$. Ask for integer vectors $u,v$ of squared lengths $x^2+1,N^2$ with $u\cdot v=-Nx$. Exactly 24 ordered pairs lie in coordinate planes and are publicly known. Each of the other 48 reveals a proper factor through the gcd of the three coordinates of $v$. The count is known before finding a witness. The missing operation is to construct any one of the 48 efficiently on general inputs. [Construction, counts and prior work](mixed-ternary-embeddings.md)

**What one extra dimension supplies.** For every primitive positive binary Gram matrix of odd square determinant, we can sample all its primitive embeddings in four dimensions exactly and uniformly in expected polynomial bit time. This uses the classical quaternion factorization and one public sphere sample. For the exact same Jacobi-selected form, a second public sampler includes all four-dimensional representations, with every possible coordinate gcd. A proper gcd then occurs with probability of order $1/\sqrt N$ on balanced semiprimes, compared with $2/3$ in three dimensions. Prescribing the shape of a primitive ternary normal, even on a uniformly random attainable class at the fixed $N$, is enough to extract modular square roots. Earlier four-square work sampled points and weighted their coordinate gcds. Pall and Hunsucker already treated existence and counts for forms. [Quaternion sampler](quaternion-gram.md) · [Uniform law and dimension drop](quaternary-embedding.md) · [Prescribed shape reduction](prescribed-ternary-embedding.md) · [Earlier point sampler](four-square-incidence.md)

**Integer hulls revisited for consecutive inputs.** The global hyperbola hull and its single-input factoring bound were already recorded. Updating a clipped hull after each reported divisor streams all divisor pairs in a product interval with work controlled by the initial hull and the number of actual pairs. It found all 309 pairs with divisor in $[2200,4300]$ across 512 consecutive inputs after initializing 92 vertices. [Interval sieve, scope and known bounds](hyperbola-hull-sieve.md)

**Already explored — multiplication carries and digit polynomials.** The earlier bidirectional search retained all $2^{k-1}$ low-bit branches at the three tested depths $k=4,6,8$. Landau and Immerman already discussed correcting digit polynomials for carries. Breuillard and Varjú explicitly described factoring the ordinary digit polynomial and evaluating its factors at two. For random distinct equal-bit-length primes, Kogler's 2026 twin-polynomial bound implies that the chance this method splits their product is at most $N^{-0.103759\ldots+o(1)}$. Small input-dependent multipliers and base $-2$ also have a density bound. [Original search and counts](https://github.com/kasper0406/factoring-connection/blob/c6de6b5/notes/codex_r2_generic_ring.md#L501-L515) · [Landau and Immerman, §5](https://web.cs.umass.edu/publication/docs/1992/UM-CS-1992-066.pdf#page=14) · [Breuillard and Varjú, §1.1](https://arxiv.org/pdf/1810.13360#page=2) · [Semiprime proof](native-digit-polynomial-bound.md) · [Multiplier bound](native-digit-variants.md)

**What the carry follow-up adds.** The input alone suffices if the multiplication carries follow two short linear recurrences, one from each end. This promise is exponentially rare in the prime bit length. In the separate binary-polynomial parity test, even wrong carries sometimes recover a factor. Allowing two bit flips around zero split 114, 15 and 2 of 1,024 random inputs at 12, 16 and 20 bits per prime, and zero at each of 24, 32, 48 and 64 bits. The proof bounds even these accidental successes for predictors using only the bits outside a sufficiently long window. Reopen for an operation on the whole input that yields the required divisibility on a non-negligible fraction of ordinary semiprimes. [Recurrence decoder](carry-recurrence.md) · [Parity tests](carry-syndrome-bounds.md) · [Window bound](carry-syndrome-windows.md) · [An example distinguishing the integer and binary-polynomial tests](signed-digit-lifts.md)

**Unlabelled residue lists can be combined, even with errors.** A five-dimensional lattice recovered a factor of a planted 325-bit semiprime from 32 unordered pairs of residues, one correct entry per pair. These lists represent over four billion CRT combinations. With a lower bound on total agreement, a second test recovered a factor even though 8 of 24 lists had no correct entry and their positions were unknown. The method uses the known condition $r\mid N$ alongside the supplied lists. When each list depends only on $N\bmod\ell$, random selection of one member shows that the fraction reaching the required score has the same upper exponent as single predictions. [Decoder, bounds and checks](list-order-window.md)

**Input sources checked.** Taking the prime divisors of every positive proper binary substring of $N$, even with their factorization available, rarely provides enough divisibility in a hidden $r^2-1$ on random balanced semiprimes. The best single prefix or suffix has a sharp $N^{-1/4+o(1)}$ coverage rate at the quarter threshold. Direct gcds with all proper words split at most $N^{-1/2+o(1)}$ of the inputs. Fixed fractional powers $\lfloor N^\alpha\rfloor$ for $0<\alpha<1$ also give a power saving. In a separate test of quadratic norms, prime-power vertices between $\sqrt N$ and $2\sqrt N$ form a matching. A factor-revealing combination in that band already contains a single edge giving Fermat's factorization. [Binary end cuts](digit-order-support.md) · [All contiguous words](interior-order-support.md) · [Fractional powers](factoring-with-an-order-hint.md#prime-support-of-rounded-fractional-powers) · [Quadratic norm graph](near-square-prime-norms.md)

**Already explored — combining information from $p-1$ and $p+1$.** October's Theorem S tried the mixed residues and recovered all 128 planted cases with a large divisor shared by $p^2-1$ and $q^2-1$. A short list of $O(\log\log N)$ candidate primes now suffices when their powers account for $N^{1/4+\epsilon}$ of either factor's $r^2-1$, with no requirement on the other factor. The remaining problem is choosing those primes from $N$. Even granting every prime dividing a preselected fixed-degree primitive polynomial $F(N)$, the fraction of random balanced inputs reaching the quarter threshold is at most $N^{-1/4+o(1)}$. The exponent is attained for $F(N)=N-1$. This closes that source of hints as a general strategy. [October experiment](../../notes/specialfam_results.md#5-theorem-s-smooth-common-part--coppersmith-r18-2) · [One-factor recovery, sharp density bound and tests](sparse-order-support.md)

**Two other ways of supplying the hints.** Separate weights can combine two supplied congruences that miss the previous determinant bound even after pooling them. Predicting one residue from $N\bmod\ell$ for each prime $\ell\le(\log N)^A$ reaches quarter-log agreement on at most $N^{-1/(4A)+o(1)}$ of random balanced inputs for fixed $A>1$. Using shifted remainders $N-(\lfloor\sqrt N\rfloor+j)^2$ in pairwise coprime full-modulus coordinates also rarely reaches the weighted bound. Enforcing the local fact that a divisor of $N$ is a unit modulo primes coprime to $N$ changes the determinant radius by a constant factor. [Weighted hints](factoring-with-an-order-hint.md) · [Local predictions and square remainders](local-order-predictions.md) · [Unit restrictions and the known factorial constant](mellin-local-residues.md#how-much-do-local-unit-restrictions-buy-in-a-lattice-determinant)

**Uniform intermediate lattices across all indices.** For every even $d$, an exact sampler takes only $N,d$ and returns a uniform lattice between $N\mathbb Z^d$ and $\mathbb Z^d$ in expected polynomial bit time. For odd $d$, just the index of a uniform draw splits a nonsquare input with two distinct primes with probability at least one half. The even sampler uses classical subgroup counts to discover the rare exceptional local types at their correct probabilities. On balanced semiprimes its index yields a factor with probability $O(1/p+1/q)$ uniformly in even dimension. Projecting and intersecting usually leaves two endpoints with a cyclic quotient of order $N$. Selecting a strict intermediate already requires a divisor. [Sampler, prior art and proofs](sublattice-sampling.md) · [Dimension reduction](sublattice-slicing.md)

**How much of a hidden order an exponent must share.** For balanced $N=pq$, a supplied integer $e\asymp\sqrt N$ lets a weighted lattice recover a factor in polynomial bit time whenever $\gcd(e,p\pm1)>N^{1/(2\sqrt2)+\eta}$ for either prime and fixed $\eta>0$. One affine identity behind the result is $gq\mid\gcd(eN,N-q)$ for $g=\gcd(e,p-1)$. Finding the shared divisor or factoring $e$ is unnecessary. The three tested powers of $N$ rarely meet the criterion on balanced prime pairs. With $e=\lfloor\sqrt N\rfloor$, a frozen public decoder split 1 of 1,024 held-out inputs, at the smallest prime size tested. The open step is constructing an exponent that meets it on general inputs. [Order hint, known lattice bounds and unplanted tests](factoring-with-an-order-hint.md) · [What powered interval sampling adds](power-window-orders.md)

**Reusing the Coppersmith interval.** On balanced $N=pq$, a random window of width $W\asymp N^{1/4}$ meets exactly one prime's multiples with probability $W/p+W/q-2W^2/N=\Theta(N^{-1/4})$. This makes the two local ranks disagree that often, which still takes exponentially many draws in the bit length. Ranking a polynomial pool of uniform centers or choosing from a fixed polynomial-size menu of short rational formulas cannot close the gap on average. Known factorers already imply exact size-weighted sampling on balanced inputs when run on rare draws. Our square-root-weighted sampler caps each draw at 96 polynomial-work window searches, and a separate expected-time sampler handles repeated prime factors. [Construction and bounds](coupled-rank-windows.md) · [All-modulus sampler](weighted-sublattices-general.md) · [Splitting trial for any composite](affine-divisor-scales.md)

**Uniform matrix projectors.** On $M_d(\mathbb Z/N)$ the public sampler for ordered decompositions into $s$ labeled summands works when $s\mid d$. When $s\nmid d$, a uniform draw yields a proper factor with probability at least $1-1/s$ at two distinct primes. An exact public sampler for the common-rank part works for every $d,s$. Two Schur complements computed from a single even-dimensional projector supply both neighboring odd ranks. A prime-dependent choice between them supplies a scalar idempotent. [Sampling and exact approximation boundary](projector-sampling.md) · [Schur calculation](projector-compression.md)

**Already explored — circles and predictors.** For input $a^2+1=pq$, a circle-prefix evaluator recovers the same hidden point as the original predictor. The shifted-circle variation asks whether points of squared norm $N^2+1$ reveal a factor of $N$. Even with every point supplied, the fraction of balanced prime pairs in $[R,2R]$ split by any fixed-degree polynomial in one point with polylogarithmic coefficients is at most $R^{-1/2+o(1)}$. The proof also covers all small nonzero shifts $k$ and positive multipliers $A$ in $AN^2+k$. This closes the single-point gcd tests in that range. [Original predictor equivalence](https://github.com/kasper0406/factoring-connection/commit/bf0ebd0) · [Coverage proof, example and prior art](shifted-circle-gcd.md)

**Four squares with modular constraints.** Given odd $N$, take a point of squared norm $N^2$ together with $k$ residues that annihilate all four coordinates modulo $N$. We can sample the tuple uniformly in expected polynomial time from $N$ alone for every $k\ne2$. At $k=2$ a uniform tuple gives a uniform divisor after a short rejection step. Each conditional distribution with one scalar fixed is easy, but alternating these updates takes $\Omega(\sqrt N)$ steps from a primitive point on balanced semiprimes. This is a separate question from the earlier collisions between two norm-$N$ quaternions. [Proof, prior art and exact checks](four-square-incidence.md)

**Sampling the level-11 norm form.** The earlier theta identities counted solutions of $x^2+xy+3y^2+z^2+zw+3w^2=N$. There is now an exact uniform sampler for these solutions at every positive $N$, using only the input in expected polynomial bit time. Its ideal-class test is also publicly computable. At $N=19\cdot29$, it accepts exactly three fifths of the lines over either prime for each fixed line over the other. Comparing a sampled line to any reference selected before the sample takes order $\sqrt N$ trials to split balanced semiprimes. For both this form and four squares, low-degree gcd tests homogeneous in each of several independent sampled points rarely split unless the polynomial vanishes identically at just one prime. In that case a public modular test already exploits the identity. [Sampler and class bit](level11-sampling.md) · [Polynomial tests and precise scope](quaternion-trace.md#several-independent-norm-representations)

**Quaternion frames and the earlier predictor question.** Fixing one prime component was already tested with the level-11 class bit. Recording the full transport matrix modulo a power of two $M$ gives a public label computable in expected polynomial bit time. On balanced $N=pq$, every row looks like the full distribution when $M^3=o(q)$, and excludes almost all its mass when $M^3/q$ grows without bound. The spectral input is known. Matching two distinct lines by equal labels still gives a proper gcd with probability at most $N^{-1/2+o(1)}$ among uniformly sampled matches, for every precision. Above $M=2\sqrt{\max(p,q)}$ it gives zero. A supplied intermediate prime-step label at $M\asymp N^{1/4}$ recovers a factor by a constant number of lifts. Computing that label from the composite endpoint remains open. Reopen this route for a public operation that identifies a common prime component or recovers an intermediate label. [Depth and exact counts](level11-depth.md) · [All-level collision bound and prior art](level11-collisions.md) · [Public label](level11-marking.md)

**Two related probes.** One fixed norm-two neighbor suffices to obtain a generator from any line after choosing the splitting. Reading the original and neighboring class bits still gives exactly flat rows at $19\cdot29$. A noncentral unit of the sampled left order does sometimes produce a proper divisor, with success at most $2/(p+1)+2/(q+1)$ and exactly zero on an infinite balanced family. [Neighbor construction](level11-neighbors.md) · [Unit probe](level11-automorphism.md)

**Counting one-scalar prefixes.** For odd $N$, the number of tuples with scalar in $[0,B]$ now has a deterministic relative approximation in time polynomial in the bit length and inverse tolerance. For $[1,B]$, even a 25%-accurate count locates the smallest prime factor of every odd composite by binary search. Counting the zero scalar contributes $8\sigma(N^2)$ at every cutoff. Subtracting the two public estimates loses the first-factor jump on balanced inputs. Reopen this approach for a way to bound the error relative to the positive-scalar count itself. [Algorithms, example and proof of both directions](four-square-prefix.md)

**Mellin smoothing and complex continuation — explored.** On distinct semiprimes, one real reading to error $1/(4N)$ already determines $p+q$. For general factoring, two real readings per split, at inputs $N$ and $N^2$, give a multiple of a hidden cubic group order after exact cubes are removed. The existing randomized splitter then applies. At inverse-polynomial accuracy in the bit length, the constant 1 fits every frequency even after raising a large balanced semiprime to any positive integer power. The current evaluator obtains the finer readings by trial division. A public congruence calculation gives the exact residue of the needed integer modulo at most 1152 on distinct semiprimes coprime to 6. This is the maximum forced by the local product alone. Reopen for a supplier using further arithmetic information. [Residue algorithm and powered-input bounds](mellin-local-residues.md) [Earlier decoder](mellin-four-squares.md#locating-a-prime-from-the-magnitude-at-real-part-two) · [Two-reading proof, precision bound and checks](mellin-four-squares.md#two-real-readings-per-split)

**Why the target changed.** Answering parity on *every* aligned lower-half interval encodes parity-SubsetSum, even with the complete factorization supplied, the right-hand side fixed to 1 and the modulus squarefree. The reduction places every target subset sum in one ordinary binary block and takes randomized expected polynomial time. Its hard family uses an unbounded number of distinct primes. For a product of two distinct odd primes there are four roots, obtainable by CRT from the factors. Preserve unrestricted parity as a counting benchmark and assess factoring proposals on the path decisions they need. [Proof, analytic input and checked examples](fixed-one-window-hardness.md)

**Separating a translated batch and recovering its witness.** For every composite $N$, monic nonconstant $H$ and binary exponent $m>0$, an expected-polynomial-time procedure either splits $N$ or chooses a shift $c$ and computes an inverse $L((c-X)^m)=X$ on the squarefree support of $H$. It can then recover the candidate for any scalar target, including one chosen after the shift. For the mixed roots of $X^2-1$, $c=1$ already gives that inverse. Constructing a target that picks different signs at hidden primes remains open. Correlating the target with the shift through a product of binary powers of low-degree polynomials still requires a usable exponent for dense success, up to explicit identity and small-prime cases. [Proof, inverse, and correlated-target tests](separating-shifts.md)

**Batching seeds and the exponent still needed.** A translated cyclotomic trace takes the failed orbit on $31{,}439$ to a seed revealing 211. The parameters were selected using the factors. A degree-$D$ determinant can test all roots of $(X-c)^m-u$ in time polynomial in $D,\log m,\log N$ against any supplied monic degree-$D$ polynomial. With fresh uniform translations, frequent success already supplies a usable multiple of a hidden prime’s multiplicative order. The coefficient-gcd method of Bach, Miller and Shallit (1986) splits arbitrary odd composites when an exponent covers a single hidden norm-one order $(r^d-1)/(r-1)$, even for odd $d$. Finding that exponent for each input remains open. A shared polynomial-size menu of primitive bounded-degree polynomials in $N$ rarely supplies it on balanced semiprimes. [Batch construction, exponent splitter and coverage bound](translated-batches.md)

**Choosing an additive-test seed from the input by powering.** At $N=31{,}439$ an exhaustive certificate proves the additive gcd stays constant on **every** powered orbit and equals $\gcd(x(x+1)(x^2+x+1),N)$ at the initial seed. Even a common primitive root can miss forever. At $x=2^N\bmod N$ the public test returned a factor on 34 of 107,416 balanced small semiprimes missed by the original seed and all listed controls. Both orbit scans missed all 3,000 larger sampled inputs. Propagating both 2 and 3 from the beginning has negligible average coverage even over polynomially many depths. For the calculation that forms $1+x$ after powering, the bound leaves open primes at which 2 has nearly full multiplicative order. [Measured gains, scope of the bounds and normalized updates](powered-additive-seeds.md)

**Earlier predictors, circle prefixes and the additive power test.** The circle-prefix decision on the two-orbit family recovers the same hidden orbit as the earlier predictor. The scalar test on $(1+x)^N-x^N-1$ was also studied modulo $N$. Reading further digits can produce a factor, but on every odd semiprime $N=pq$ with $p<q$, a uniform seed gives an *additional* split with probability at most $O(p^{-1/3})$ at any precision. Fixed menus of polynomially many short rational seeds also have negligible mean success on balanced prime pairs, even including the first digit. Reopen this particular test for a concrete way of choosing a seed from the input that evades those bounds. The general evaluator remains open. [Circle-prefix equivalence](https://github.com/kasper0406/factoring-connection/commit/bf0ebd0) · [Earlier additive tests](https://github.com/kasper0406/factoring-connection/commit/d61476b) · [Digit bounds and reproducible checks](additive-power-lift.md)

**Cyclotomic evaluation at higher precision.** A public power map gives exactly computable values of $\Phi_N$ modulo $N^j$ for every $N$ and $j$. For $N=pq$, reducing the lifted base to its ordinary representative changes the next digit by a quantity involving $p+q$. An evaluator correct on an inverse-polynomial fraction of uniform canonical units would split every distinct odd semiprime in randomized polynomial time. One call per trial suffices when $p\nmid q-1$ for $p<q$. Formulas acting separately on the two prime residues have at most $O(1/p)$ exact-digit success on the generic inputs. An efficient way to produce that digit using the integer representative remains open. [Construction, decoding proof and tested formulas](canonical-cyclotomic-lifts.md)

**Closed for random targets — combining any number of short fractions.** Distinct fractions representing the same target force the input modulus to divide a nonzero determinant. Counting its possible balanced semiprime divisors shows that, averaged over these inputs, even one dependency among all height-at-most-$N$ rows is rarer than any inverse polynomial in the bit length. This covers polynomially many independent uniform square targets and polynomially many independent consecutive-square pairs, with a factor base of polynomial size fixed before drawing targets. Multiplying the height cap by any fixed power of the bit length gives the same bound. [Proof, scope and exhaustive checks](short-rational-coverage.md)

**Already tried — forcing a shared denominator on consecutive square targets.** Earlier doubling experiments found that 9,537 of 9,926 consecutive hit pairs gave the same relation. The construction with squares $t,t+1$ does add a few distinct hits. At 96 bits it increased coverage of $t/(t+1)$ from 17 to 19 of 4,096 targets. With base primes up to the squared bit length, the probability of cancelling all outside-base odd exponents with one height-$N$ fraction from each target is at most $N^{-1/4+o(1)}$ at each balanced semiprime. [Earlier doubling experiment](../../notes/zroute_results.md#8-experiments-pre-registered-toy-sizes-correctness-and-mechanism-only) · [Correlated-target proof and measurements](short-rational-relations.md#forcing-cancellation-between-consecutive-square-targets)

**Short rational relation evaluator (November 28).** For a unit target, we can test in polynomial bit time whether *any odd subset* of *all* fractions of height at most N gives a smooth relation. On the matched 96-bit cohort, exactly 17 of 4,096 targets qualified at base cutoff 96². Pooling ordinary public targets split the four 48-bit controls. Increasing the budget to 8,192 per modulus still yielded no public dependency at 64 bits. Supplying a known product representation for each target split all four 64-bit controls at 4,096 per modulus. At 80 bits the same labelled method had no dependency at 8,192 per modulus. [Matched controls](short-rational-relations.md#does-a-known-exponent-make-the-evaluator-cheaper) · [Constructor and measurements](short-rational-relations.md)

**Baselines for the general window.** Without factors, the [certified local lattice](../ellipse_disk_mod8/native_dyadic.md#a-larger-exact-block-via-the-standard-univariate-coppersmith-construction) covers intervals or unit-step progressions of order √N candidates per block. With the prime powers supplied, [meet-in-the-middle counting](../ellipse_disk_mod8/factored_window.py) handles any interval in $O(2^{\lceil k/2\rceil}\operatorname{polylog}N)$ bit time for $k=\omega(N)$. Write each root as a sum of signed CRT idempotents modulo N, split the k signs in half and sort the right residues. For each left residue, two binary-search range counts account for the ordinary and wrapped sums. Checks matched brute force on 1,996 windows over every odd modulus from 3 through 999. Since $k!\le N$, this postprocessing costs $N^{o(1)}$. Combined with [Harvey's deterministic factoring bound](https://arxiv.org/abs/2010.05450), this gives an unconditional $N^{1/5+o(1)}$ upper bound for the general scalar. For bounded k the postprocessing is polynomial in the bit length. A uniform polynomial bound with unbounded k does not follow from this algorithm.

**What factoring itself requires.** A weaker sufficient task is to guide one descent from the lower half to a block of length $2\lfloor\sqrt N/16\rfloor+1$ containing a mixed root. Odd inputs with at least two distinct prime factors have such a root in the lower half by CRT and negation. At an occupied node either occupied child is acceptable. This takes at most $\tfrac12\log_2 N+O(1)$ decisions before the certified local algorithm can recover a root. Even a deterministic guide that makes at most a fixed $e$ wrong choices on the path to some target works: try all subsets of up to $e$ depths, flipping the guide at those depths and recomputing it on each resulting prefix. Pad finished paths if needed. The run matching the target path's error set reaches the target block by induction. This costs $O((1+d)^e)$ runs at depth $d$, each polynomial in the input bits if the guide is. No correctness on off-path prefixes or exact window count is required. A polynomial-time factorization would itself supply such a guide from the initial node by constructing one mixed root via CRT. This converse concerns the path task only. No public guide with the stated error guarantee is known here.

A guide may instead flag uncertain children. If along a target path it flags at most $u$ decisions and its unflagged choices on that path are correct, explore both flagged children with a per-path budget $u$. This visits at most $(d+1)2^u$ nodes at depth at most $d$, even if off-path flags are arbitrary. Thus $u=O(\log\log N)$ flagged decisions are affordable. The [rational-center exclusions](single-quadratic-count.md#coverage-of-rational-center-root-exclusions) illustrate the unresolved arithmetic step: allowing all short denominators covers every residue, while at a mixed root every covering denominator shares a proper factor with N. No bound on the number of uncertain decisions follows.

**Already tried — binomial prefix via block products.** The [prefix gcd identity](cartier-paths.md#formal-multiplication-on-the-gaussian-cm-curve) identifies its overlap with lcm(1,…,T). Screening the integers through T in batches reuses the [Pollard–Strassen construction already recorded in the divisor-cover audit](../../notes/divcover_results.md). For squarefree N the overlap is exactly gcd(N,T!); repeated prime factors require capping multiplicities. Reimplementing the block search does not improve its dependence on T. Reopen this route if there is a way to evaluate the overlap with a better proved cost.

**Already tried — Frobenius tests on algebraic inputs.** The [root-set coverage proof](bounded-quadratic-roots.md#powering-from-one-algebraic-root-set-into-another) covers both conjugates and different target polynomials. Any shared polynomial-size menu of explicit monic source/target pairs misses almost all inputs in a specified balanced prime-gap family when the observable is a proper gcd of the powering resultant. Changing fields, roots of unity, or targets within such a menu is covered. Input-specific construction and different observables remain open.

**Single-query cyclotomic benchmark.** After stripping 2 and 3, one residue of Φ_(Ln)(4) modulo L², with L the first power of three above n, gives the full totient. The [end-to-end control](check_cyclotomic_reduction.py) split all 305 test inputs using at most one query each and the same decoded exponent throughout recursion. It computed reference answers by exact integer divisor-product recursion, which uses divisor enumeration and integers exponentially large in the input bit length. The [reduction](bounded-quadratic-roots.md#one-residue-of-the-input-indexed-cyclotomic-polynomial) is verified; efficient residue generation is still the open step.

**Ternary evaluator ledger.** On N=pq with p≡1 and q≡2 modulo 3, the first unresolved computational test is to produce Φ_(3N)(4) modulo 27 from N alone. A uniform evaluator modulo 3^(h+1) would recover q in polynomial time for h of order log N. The reference computation uses the factors.

| Approach tried | What we learned |
| --- | --- |
| Decode at fixed index 3N | Each additional ternary digit of the supplied residue gives one more digit of q. [Runnable exact check](check_fixed_index_lift.py) · [Proof](https://github.com/kasper0406/factoring-connection/commit/e4d999c) |
| Decode the sum at bases 4 and 16 | Two residues at index 3N recover p+q for all distinct primes above 3, including equal residue classes. [Proof](bounded-quadratic-roots.md#one-residue-of-the-input-indexed-cyclotomic-polynomial) · [Exact check](check_fixed_index_sum.py) |
| Use reciprocal arguments at index n | The original reciprocity identity gives Φ_n(4)/Φ_n(1/4)=4^φ(n). For n>1 coprime to 3 both values are units modulo 3^(h+1), since Φ_n(1) divides n. Supply the second argument as the modular inverse of 4. The order of 4 is 3^h, so three tests per digit recover φ(n) once 3^h>n. Exact divisor recursion agreed for all 333 eligible n from 2 through 500. This variant allows a precision-dependent second integer argument and still requires cyclotomic evaluation. [Original reciprocity reduction](bounded-quadratic-roots.md#one-residue-of-the-input-indexed-cyclotomic-polynomial) |
| Evaluate with the factors supplied | For any index n, any base b≡1 modulo 3 and precision h, truncated series evaluate Φ_n(b) modulo 3^h in polynomial bit time. [Implementation and exact checks](factored_cyclotomic.py) · [Derivation](bounded-quadratic-roots.md#evaluation-from-the-prime-factorization) |
| Move the base to a multiple of 3 | A scan of divisors below the precision computes the residue on unfactored distinct semiprimes. At base 3 the first factor-dependent digit occurs at position min(p,q), counting from zero. For general indices evaluation at these bases is equivalent under polynomial-time oracle reductions to computing the Möbius function. [Proof and checks](bounded-quadratic-roots.md#evaluation-at-multiples-of-three) |
| Vary coprime index multipliers at fixed ternary precision | For bases congruent to 1 mod 3, every response at precision h is determined by the two prime residues mod 3^h and the public query parameters. [Proof and collision check](bounded-quadratic-roots.md#varying-coprime-index-multipliers-at-fixed-precision) |
| Change the prime and keep precision at two digits | For n with at least two distinct prime factors, Φ_n(1+ℓ)≡1+ℓφ(n)/2 modulo ℓ² for every prime ℓ. CRT recovers φ(n) when the product of the queried primes reaches n/2. This is the original derivative reduction with small public moduli. [Proof and check](bounded-quadratic-roots.md#two-digits-at-several-primes) |
| Replace the CRT digit by all locally possible digits | On N=pq, for odd ℓ not dividing N, the possible values of φ(N)/2 modulo ℓ are the affine image (N+1−s)/2 of the existing hyperbolic sieve s=x+N/x. Its (ℓ+(N/ℓ))/2 entries use the Legendre symbol (N/ℓ). The CRT reconstruction above requires the actual digit. [Prior sieve and CRT analysis](../../notes/signsplit_results.md) |
| Tolerate incorrect digits across primes | For predicted factor-sum residues with modulus product M, error-prime product B, and sum bound H, continued fractions and a quadratic check factor the semiprime whenever 2HB²<M. The decoder needs no error locations. [Derivation](bounded-quadratic-roots.md#two-digits-at-several-primes) |
| Predict each CRT digit from N modulo its own prime | On random balanced semiprimes with factor scale X, even allowing each sum guess to use N modulo a predetermined modulus whose lcm with the target prime is at most X^(1−ε), polylogarithmically small target primes give only O(log log X) expected correct log-weight, versus Ω(log X) required by the continued-fraction guarantee. [Bound and finite check](bounded-quadratic-roots.md#two-digits-at-several-primes) |
| Predict the residue modulo 27 from fixed tests | Even combining N modulo a fixed M with exact root counts for any finite list of fixed integer polynomials admits collisions. On the balanced family conditioned on N≡−1 modulo lcm(M,9), the sharp limiting success rate with these observables is 2/3. [Collision proof](https://github.com/kasper0406/factoring-connection/commit/f443a4e) |
| Extract a cube root at the hidden prime | An extractor correct on random cubes with inverse-polynomial probability already gives randomized polynomial-time factoring on this promise, assuming polynomial extraction time. [Reduction](https://github.com/kasper0406/factoring-connection/commit/b23aa9b) |
| Construct the root by public exponentiation | For a private unit x and a=x³, testing a^e against x gives the same gcd as the existing powering test with exponent 3e−1. [Identity](https://github.com/kasper0406/factoring-connection/commit/b5023cf) |
| Represent a multiple of N by an Eisenstein norm | For N=pq with q≡2 mod 3, q dividing a²−ab+b² forces q to divide both coordinates (the norm modulo q is a field norm). Thus any nonzero pair modulo N whose norm vanishes gives q=gcd(a,b,N). For example, (15,5) has norm 175 for N=35. [Earlier Eisenstein analysis](../../notes/periodfind_results.md) |

**Complex Fourier sampling overlap.** For N=pq with distinct primes,
the nonunit mask f(x)=1[gcd(x,N)>1] has unnormalized Fourier
transform q·1[q divides k]+p·1[p divides k]−1 by inclusion-exclusion
on the two additive subgroups. Sampling k with probability proportional
to |f̂(k)|² gives a proper gcd with probability
((p−1)(q−1)²+(q−1)(p−1)²)/(N(p+q−1)), tending to one as both
primes grow. Numerical FFTs gave 0.623377, 0.823926 and 0.975656
at N=35,187,10403. This uses a different sampling distribution from
the Fourier transform of the unit mask. Computing the full FFT takes
a length-N array. Rejection sampling the support of f already finds
a factor at every accepted nonzero point and takes order √N draws
on balanced semiprimes. A classical polylogarithmic sampler for the
spectral distribution would suffice; the energy identity provides no
such sampler. [Earlier Ramanujan spectrum and sampling analysis](../../notes/conn_ana.md)

**Can the existing heavy-frequency search sample this spectrum?**
For any nonzero complex weighting supported on s of the N residues,
Cauchy–Schwarz gives |f̂(k)|²≤s∑|f(x)|². Parseval therefore bounds
each frequency's share of total energy by s/N. For the nonunit mask,
s=p+q−1, so on balanced semiprimes even arbitrary phase weights leave
every individual share O(1/√N). A union of L translates gives the same
bound multiplied by L. For bounded weights the normalized mean Fourier
coefficient itself is at most s/N by the triangle inequality. These
bounds do not address direct sampling of the aggregate spectrum.
The existing [Salié-sum reduction](salie-quarter.md#recover-a-factor-from-approximate-values)
does obtain a constant individual coefficient from a dense function;
it needs a public approximation to the normalized sum with RMS error
at most 1/2 over unit scales. That approximation is the open operation.

### Salié evaluator research ledger

**Open target.** For an unfactored odd semiprime N and a requested unit c, predict whether the normalized Salié magnitude is at least one. An inverse-polynomial accuracy gain over always answering yes on that same N suffices for a randomized polynomial-time split. Always-yes accuracy tends to 61.6625% as both factors grow. [Threshold reduction](salie-quarter.md#beating-the-always-yes-threshold-classifier-on-a-semiprime) · [Explicit semiprime tolerance, 0.95 to 1.05](salie-quarter.md#a-five-percent-promise-gap-for-semiprimes)

| Approach tried | Result and scope |
| --- | --- |
| Numerical magnitude | With the prime powers supplied, one cosine per prime power evaluates the complete sum. From N alone, a public cosine baseline has limiting RMS error 1.14320 on semiprimes. An inverse-polynomial MSE improvement over its finite-input score suffices for a split. [Factored evaluator](salie-quarter.md#factored-evaluation-for-all-odd-moduli-and-scales) · [Baseline and recovery](salie-quarter.md#factoring-from-any-inverse-polynomial-mse-gain-over-the-public-cosine) |
| Thresholds and comparisons | A fixed-threshold oracle on the original N gives a split for any odd N with multiple distinct primes. The magnitude-ordering and auxiliary-prime reductions give alternative oracle formulations. [Original modulus](salie-quarter.md#splitting-the-original-modulus-with-the-fixed-threshold) · [Ordering](salie-quarter.md#factoring-with-magnitude-comparisons-alone) · [Auxiliary primes](salie-quarter.md#one-fixed-magnitude-threshold-on-augmented-inputs) |
| Error tolerance | Log magnitude to error 1/32 or magnitude to sufficiently small constant RMS error suffices on odd moduli. Adding k known prime squares reduces transferred RMS error by a factor of 2^(k/2) for evaluators valid on the augmented inputs. [Log magnitude](salie-quarter.md#factoring-from-the-logarithm-of-the-magnitude) · [Constant error](salie-quarter.md#constant-additive-accuracy-for-the-magnitude) · [Amplification and zero baseline](salie-quarter.md#error-compared-with-returning-zero) |
| Grouping by phase or interval | The public inverse partner has the identical summand. A third distinct partner gives a factor. Single-phase weights are equivalent to a quadratic residuosity decision. Short Fourier completion evaluates the public part of the signed interval to normalized RMS error 1/16. The hidden translate remains open. [Inverse partners](salie-quarter.md#grouping-summands-with-the-same-phase) · [Phase weights](salie-phase-weights.md) · [Interval evaluator](salie-phase-bins.md#computing-the-two-public-translates-at-the-required-scale) |
| Equality and doubling | Magnitudes agree exactly when the two scale squares agree. A length-L doubling window has mean log magnitude within log(N)/L of zero and vanishes exactly when 4^L≡1 mod N. These tests are polynomial-time on unfactored inputs. [Equality and field](salie-quarter.md#equality-of-magnitudes-at-two-unit-scales) · [Window identity](salie-quarter.md#averaging-log-magnitudes-along-doubling-scales) |
| Predicting from intervals of c² mod N | On balanced semiprimes, B freely placed no-intervals gain at most O(B log N/√N) over always-yes. The tested square-bin sign correction obeys the same order bound for MSE gain. Every fixed benchmark bin favored yes. [Classifier bounds](salie-quarter.md#a-factor-free-sufficient-test-for-threshold-advantage) · [Magnitude experiment](check_square_bin_magnitude.py) |
| Turning trained predictions into factors | The full FFT split both small benchmarks. Random frequency orderings with the same gcd checks had 66.75% and 23.48% chances of matching the observed ranks. The experiment used order N log N operations. [End-to-end control](https://github.com/kasper0406/factoring-connection/commit/bd91247) |

**Where the search stalled.** The product, character, correlation, and run-count reductions all leave a global quantity to evaluate. The next benchmark is a public computation on a wide interval where the current evaluator returns unresolved. Report the interval width, bit-operation cost, and assumptions about N. A proved improvement on a specified family is worth recording even before it covers all N. For the CM proposal the corresponding benchmark is an explicit auxiliary value with certified divisibility and size, together with its public construction cost.

| Approach | What we know | What would advance it |
|---|---|---|
| Wide intervals with a small-prime power dividing N | For roots of one, extract a prime power s from N=sm by trial division through the bit length. Two progressions reduce total exceptional length up to s⌊√m⌋ to short quadratic lattices modulo the remaining cofactor. [Implementation](check_lower_half_prefix.py) · [Width proof and checks](single-quadratic-count.md#wide-intervals-via-an-extracted-prime-power) | The width gain is √s. Balanced semiprimes with both primes above the trial bound receive no gain. |
| Balanced-semiprime control for wide queries | The [public small-multiplier baseline](check_lehman_window_baseline.py) tests 256 integer square roots after computing the 32 starting points, then counts the four roots if it finds a split. For k=ij the matching center is ip+jq; its excess over 2√(kN) is (ip−jq)²/(ip+jq+2√(kN)). At p sizes 16, 32, 48 bits, all 100 draws per size with q=nextprime(⌊3p/2⌋) resolved the second-quarter query. Controls drawing q near a random point between 1.35p and 1.65p resolved 11, 0, 0 of 100 respectively. All answers agreed with CRT. | This is a known [Fermat/Lehman control](../entropy/round1/gates.cpp), with multiplier one included here. Benchmark future interval methods on the misses to measure gain beyond finding an existing square witness. |
| Second-quarter mask | A [dyadic rational sign filter](single-quadratic-count.md#a-compact-rational-filter-for-the-second-quarter) of degree O(log² N) gives total error at most 1/4 over the roots, with no guard band. | Evaluate the rationally weighted root sum from N without enumerating roots. |
| Property sieve for balanced factor pairs | The existing [hyperbolic sieve analysis](../../notes/signsplit_results.md) tests a candidate sum S by requiring S²−4N to be a square modulo each auxiliary prime. At N=2,989,601,243 under the promise p≤q≤2p, parity and the interval from 2√N through 3√(N/2) give 3,316 candidates. Sieving by the odd primes through 31 leaves three, including the true sum 112,716. A [clipped CRT wheel](check_factor_sum_wheel.py) visits 86 individual sums after building residue classes and certifies the lower half empty with 43 probes. At N=118464083331556819902753234409, the same fixed tests leave at least 46,495,088,640 sums in the balanced range: each complete period of 200,560,490,130 integers contains exactly 223,534,080 allowed even sums by CRT. | A [common randomized Jacobi sieve](single-quadratic-count.md#a-common-jacobi-sieve-for-all-candidate-factor-sums) separates every nonsquare discriminant up to N with high probability using O(log² N) public moduli. A [single-modulus block certificate](single-quadratic-count.md#contiguous-blocks-rejected-by-a-single-small-modulus) needs at least W/(L−1) contiguous blocks when the moduli are at most L. On the empty benchmark half, [eight rejection moments plus the interval size](single-quadratic-count.md#certifying-an-empty-interval-from-rejection-moments) certify zero survivors. The large-modulus moments were enumerated. [Small-prime CRT moments](single-quadratic-count.md#computing-fixed-order-moments-from-small-prime-filters) are polynomial-time at fixed order and certify this half using the ten odd primes through 31. [Order nine is necessary and sufficient](single-quadratic-count.md#exact-moment-threshold-on-the-ten-prime-benchmark) for this benchmark from aggregate moments alone. A [degree lower bound](single-quadratic-count.md#a-degree-lower-bound-for-small-prime-interval-certificates) rules out fixed-order nonnegative polynomial certificates for power-width intervals with polylogarithmic primes. Uniform small-prime separation on balanced odd composites implies a [least quadratic nonresidue bound](single-quadratic-count.md#a-least-nonresidue-problem-inside-uniform-small-prime-separation). An [output-size bound](single-quadratic-count.md#the-size-of-an-explicit-survivor-list-on-general-inputs) rules out polynomial explicit lists of all genuine balanced sums on general squarefree inputs. A [two-input balancing reduction](single-quadratic-count.md#two-odd-inputs-suffice-to-balance-an-arbitrary-split) extends exact balanced interval occupancy on odd composites to general factoring. A [single odd squarefree multiplier](single-quadratic-count.md#balancing-with-one-squarefree-odd-multiplier) also preserves squarefree inputs. [Ordinary Fermat search](single-quadratic-count.md#fermat-search-after-primorial-balancing) after choosing among polynomially many such multipliers misses almost all balanced semiprimes in B^(1−ε) midpoint tests for factors of scale B. A [short midpoint interval](single-quadratic-count.md#certifying-a-short-interval-of-fermat-midpoints) can be finished by an unknown-divisor lattice using its exact transformed width. Efficiently locate one surviving sum in a specified interval as the initial range grows; full-period CRT densities alone do not give that algorithm. |
| Factor-sum properties plus lattice recovery | A proposed sum residue modulo prime ℓ gives at most two residues for the larger factor q via z²−sz+N. In each progression write q=c+ℓy, center the interval, then use the existing [certified linear divisor lattice](../../src/nativemod/reductions.py) on y+c/ℓ modulo the unknown q. The [hybrid check](check_sum_residue_lattice.py) returned a factor on all 100 larger-control inputs given the planted residue modulo 17,179,869,263, and rejected a locally admissible false residue on every input. The full balanced range was used. | Produce a short list containing the actual sum residue using only N. Across a full prime modulus the square-discriminant test alone retains (ℓ+(N/ℓ))/2 residues by pairing z with N/z. The supplied residue was side information. The [low-bit decoder](check_sum_low_bits.py) also handles s mod 2^k. For an even representative s=2h, solve (q−h)²≡h²−N mod 2^k. A zero right side gives one progression of stride 2^ceil(k/2). For nonzero valuation 2v, divide out 2^(2v) and lift at most four odd square roots, yielding progressions of stride 2^(k−v); odd valuation is impossible. On the 100 unplanted 48-bit-prime controls, the first successful precision for the fixed rank-9 decoder ranged from 25 to 34 supplied low bits, median 26. This measures decoding given true bits. [Padding by 15 when needed](single-quadratic-count.md#avoiding-precision-loss-when-decoding-low-sum-bits) preserves balance and ensures four full-stride classes for every genuine sum, eliminating valuation loss. On semiprimes 3 mod 4, the [first ambiguous sum bit](single-quadratic-count.md#the-first-ambiguous-sum-bit-as-quadratic-residuosity) decides whether a specified one of ±2 is a square modulo N. Equivalently [4 is a fourth power](single-quadratic-count.md#a-single-quartic-test-for-the-first-ambiguous-bit) in the N+1 sum branch, connecting the bit to the existing quartic audit. The [norm conic](single-quadratic-count.md#where-the-norm-conic-first-detects-the-missing-bit) passes every squarefree modulus on either branch; primitive solubility modulo N² distinguishes the branches. With opposite local signs the [affine conic count](single-quadratic-count.md#counting-the-affine-conic-with-opposite-local-signs) equals twice one hidden prime minus one. [Every nonzero Fourier coefficient](single-quadratic-count.md#the-conic-fourier-transform-away-from-its-origin) is efficiently evaluable; finding one with exceptional value already yields a factor. [Fractional frequencies on the coordinate axis](single-quadratic-count.md#exact-fractional-frequencies-on-a-coordinate-axis) reduce exactly to a geometric sum over multiples of a hidden prime. The [norm-one variant](single-quadratic-count.md#uniform-sampling-on-the-norm-one-conic-and-the-accuracy-needed) permits exact uniform sampling; its cardinality minus (N−1) gives the signed prime difference. [Two samples encode that difference](single-quadratic-count.md#an-interval-logarithm-for-the-signed-prime-difference) as a unique discrete logarithm in its signed half-window with probability at least 6/π². A [known conic point order](single-quadratic-count.md#a-known-order-on-both-components-shortens-the-interval-logarithm) either splits the input by a local order mismatch or reduces the candidate count by the square of that order, up to rounding. [Primitive complex roots of unity](single-quadratic-count.md#reducing-a-characteristic-zero-torsion-point) retain their order at every prime coprime to it, ruling out order mismatch by direct reduction. [Interval bins of any primitive linear projection](single-quadratic-count.md#interval-bias-of-sampled-norm-one-coordinates) on fresh samples have negligible distinguishing advantage with polylogarithmically many bins and draws. The [same-point Jacobi label](single-quadratic-count.md#the-square-class-bit-of-a-sampled-norm-one-point) gives the product of the two local square-class signs; halving a point is equivalent to taking a modular square root of its sampler norm. [Varying the conic](single-quadratic-count.md#prescribing-a-norm-by-choosing-the-conic) embeds any unit norm in at most fifteen expected trials. [Halving uniform squares on the single circle](single-quadratic-count.md#halving-uniform-squares-on-the-fixed-circle) already suffices for general factoring, including repeated prime factors. On semiprimes, [unique odd-order halving](single-quadratic-count.md#forcing-a-split-from-a-unique-odd-order-half) suffices via randomized conic selection and negative-label planting. A [coverage bound for affine exponents](single-quadratic-count.md#coverage-of-affine-exponents-for-unique-halving) rules out polynomial-size shared menus of such powering formulas on typical balanced semiprimes. A [joint real-bin and low-bit bound](single-quadratic-count.md#combining-an-archimedean-bin-with-the-low-product-bits) limits short-list prediction even when the bin partition depends on the observed product residue. For the 97-bit example, an [exact projection certificate](check_sum_bit_projection.py) shows all 1,398,104 admissible 26-bit endings still have a lift passing the odd-prime sieve through 31 within the search interval. [Counting proof](single-quadratic-count.md#projecting-the-odd-prime-sum-sieve-onto-low-bits) |
| Shared low bits tested from the product alone | Under p<q≤2p, the [shared-suffix test](check_shared_suffix_split.py) chooses the first power 2^k whose progression width meets the rank-9 lattice certificate. If p≡q mod 2^k then q²≡N mod 2^k. Lift its at most four odd square roots from N and search those progressions for q. A missed split excludes the hypothesized suffix under the balance promise. In 100 planted 48-bit-prime cases the primes shared 32 bits while retaining separated sizes. The test used 25–26 bits computed from N and split all 100, with zero overlap with the fixed Lehman control. It split zero of the 100 original unplanted cases. | This standard modular-square-root and partial-factor combination handles a specific relation between p and q. No general shared-suffix property has been established. [Sparse signed-gap audit](check_sparse_suffix.py): choose e=1 for N≡1 mod 4 and e=−1 otherwise, so δ=q−ep is divisible by four. For a proposed δ modulo 2^k, solve (q−δ/2)²≡eN+(δ/2)²; the right side is odd, giving at most four progressions. Enumerating at most two signed powers costs O(k²) gap proposals. Factor-assisted scoring of the 100 unplanted controls at each size found one match at 32-bit p and zero at 48-bit p. For the matching modulus an N-only replay found a proper factor after 330 distinct proposals. At 48 bits the minimum observed weight was five. Treat this as a special-case baseline. In the [local null model](check_sparse_suffix_null.py), x is uniform odd modulo 2^k and the partner is N/x. The gap x−eN/x is exactly uniform on δ≡1−eN mod 8 for k≥3: each such δ gives four odd roots of (x−δ/2)²=eN+(δ/2)² modulo 2^k, since its right side is 1 mod 8. The expected two-term matches on the benchmark moduli were 1.28 and 0.0063, versus 1 and 0 observed. This comparison gives no evidence of enrichment over local guessing. |
| Curve coefficients and finite-state paths | [Higher-genus coefficient matrices](cartier-paths.md) reverse the two hidden-prime factors in the two reductions. These paths read hidden prime labels. They give no digit automaton on N. Truncating a permutation to half its states can make one order survive and the other vanish. Three small curve degrees split 73/110 toy balanced inputs with exact coefficients. | A public cubic powering control obeyed the order identity but split 0/200 larger controls via entries or determinant. For full-matrix rank the [minimum local collision degree](cartier-paths.md#minimum-degree-for-a-local-rank-drop-in-power-substitution) is max(2,ord_q(p)) at p, excluding all small squarefree quotients on those controls. Find a fast recurrence also producing a one-sided zero. In this example the weights cost large-index binomial evaluations. A [modified adjacent-binomial family](cartier-paths.md#guaranteed-witness-menu-from-adjacent-binomial-carries) guarantees a splitting witness or elementary preprocessing exit for every distinct balanced semiprime in O(log² N) public tests; evaluating the binomials remains open at polynomial bit cost. For mixed residues modulo four, the [neighbor of the Gaussian CM middle coefficient](cartier-paths.md#the-coefficient-beside-the-gaussian-cm-middle-term) is the d=4 specialization and singles out the prime congruent to one. [Formal multiplication](cartier-paths.md#formal-multiplication-on-the-gaussian-cm-curve) first becomes nonzero at that prime index; detecting it by explicit truncation requires power-size precision. [Scalar evaluations at multiples of N](cartier-paths.md#scalar-evaluations-at-multiples-of-the-modulus) admit a public logarithm and suppress the degree-p term through precision N^p. [Multiplication by N on actual points](cartier-paths.md#multiplication-on-actual-points-in-degrees-one-and-two) is bijective through extension degree two on balanced inputs; degree three can have a one-sided kernel. [Small-extension coverage](cartier-paths.md#how-often-small-extensions-can-contain-n-torsion) is negligible on typical balanced semiprimes even allowing adaptive curve choice with rational two-torsion. The [trace-one exception](cartier-paths.md#the-trace-one-exception-already-has-an-operational-cm-splitter) was already implemented by the Cheng track; even H widely spaced discriminants cover only O(log B · √(H/B)) of prime pairs at scale B. Given the [actual fundamental discriminant](cartier-paths.md#what-an-input-specific-trace-one-cm-field-would-reveal), short square-factor enumeration already recovers a typical prime without constructing a class polynomial. A [joint square-class hint](cartier-paths.md#joint-square-class-gives-a-uniform-balanced-decoder) for both factors gives a two-trial decoder for every balanced pair. With variable shifts, [binary local signs with up to one eighth corrupted](cartier-paths.md#a-noisy-sign-decoder-for-a-family-of-shifted-products) suffice for CRT recovery without balance. A [held-out small-prime valuation check](cartier-paths.md#do-cheap-coefficient-valuations-predict-the-path-type) scored 50.17% on the balanced degree-five path label. |
| Split versus inert quadratic algebra | Jacobi −1 forces opposite splitting. [Rank tests](single-quadratic-count.md#which-ranks-can-see-a-split-quadratic-algebra) invariant under algebra isomorphism and scalar extension have the same local ranks as a split control. For marked polynomial matrices of entry degree d and equal generic rank r, unequal local ranks occur with probability at most rd/(p−1)+rd/(q−1) over a Jacobi-negative parameter. | [Scalar-square decision](single-quadratic-count.md#scalar-squares-in-the-quadratic-algebra-and-the-hidden-character) does distinguish the split-prime character and is decision-equivalent to ordinary quadratic residuosity on Jacobi-positive inputs. Find a ground-field-sensitive operation of polynomial bit cost; public compact high-degree functions remain outside this bound. |
| Trace pairing on elliptic torsion | Its determinant sign for odd torsion configurations factors through the Frobenius determinant. A linear twist makes degeneracy exactly an elliptic-curve point-order test. [Proof and example at 703](torsion-trace.md) | A public way to extract finer local splitting information from the torsion algebra. |
| Intersections of two modular-curve loops | The intersection on a curve of growing level is computable from the two matrices in polynomial bit time. Each loop reduces to a short list of modular-inverse chord tests unless a path denominator gives a factor directly. [Algorithm and previous work](growing-level-intersection.md) | A joint construction of the two loops that gives a factor with quantified probability. |
| Prescribe a lattice determinant | Exact uniform HNF sampling at any fixed index and dimension uses fewer than 2.295 proposals on average. At index $N^k$, unequal local Smith types have probability $O(p^{-2}+q^{-2})$ on squarefree semiprimes, uniformly in $d,k$. [Proof and controls](determinant-lattices.md) | Use structure beyond these index filtrations. |
| Add a vector or intersect with a character kernel | A public Metropolis step preserves the uniform law on all subgroups. From aligned ranks in odd dimension $2k+1$, the expected first accepted split takes order $(p^{-k-1}+q^{-k-1})^{-1}$ steps. [Exact chain](subgroup-walk.md) | A transition that produces different ranks at the two primes with appreciable probability. |
| Differentiate the power map on matrices | Below the local characteristic threshold, noncommutative perturbations of $A^N$ only move it within its conjugacy class. Wrapping the existing binomial prefix into a shift matrix still costs order $\sqrt N$ explicit coordinates. [Proof and factor at 91](matrix-power-jets.md) | A compressed calculation of the critical rank at growing dimension or precision. |
| Primality-test residues | The [October analysis](../../notes/primality_analysis.md) already compares test rejection with asymmetric coefficient divisibility. On the 200 larger missed balanced controls, [small AKS-style checks](check_aks_window_controls.py) rejected every input. Neither individual coefficient gcds nor scalar Fermat gcds split any, for shifts 1,2,3 or the floored second-quarter endpoints and midpoint proxy ⌊3N/8⌋. Cyclic degrees were 3,5,7,11; this was a diagnostic, not a full AKS run. | Use a necessary property of factor pairs to eliminate candidates even when no gcd splits immediately. |
| Complex reciprocal phase | A [normalized Poisson kernel](analytic-divisor-window.md) equals one on divisors and at most 1/5 elsewhere. Raising it to O(log W) gives an interval sum accurate to 1/4 for W integer positions. | A direct contour shift crosses Θ(√N) poles in a balanced window. Grouping a related kernel by product error bounds leakage below 1/4 but leaves the target count as its central term. A fast collective evaluation remains open. |
| Shared linear basis for the divisor kernel | [Rank bound](analytic-divisor-window.md#rank-required-by-a-shared-linear-expansion) of at least B on (B,2B] under total absolute pointwise error below one, even with arbitrary input coefficients. | Applies to pointwise compression. For one hidden divisor, all interval totals admit a [polynomial-size shared basis](analytic-divisor-window.md#a-shared-basis-for-single-divisor-interval-totals). Computing its row from N remains open. |
| Prefix descent | At most half the bit length in parity queries, then lattice recovery. Verified on 676 odd moduli using exhaustive queries. [Lattice backend check](bounded-quadratic-roots.md#lattice-backend-check) [Decoder](check_lower_half_prefix.py) | Evaluate a wide query from N and I. |
| Inverse pairs | Swapping the two coordinates gives exactly the same parity. Separate prime-factor counts lose their overlap. [Identity](single-quadratic-count.md#swap-symmetry-gives-an-exact-interval-parity-target) · [Counterexample](quadratic-chirp.md#separate-local-sign-counts-lose-prefix-parity) | [Endpoint rectangles](single-quadratic-count.md#empty-corners-in-the-inverse-pair-box) can be pruned exactly, but a linear number of interior rows survives. [Explicit rational-center exclusions](single-quadratic-count.md#coverage-of-rational-center-root-exclusions) require Ω(N) distinct centers to cover a fixed fraction. Compute the joint parity without scanning the interval. |
| Lean and CM | The Gaussian-binomial identity sums over subspaces. A one-sided CM divisibility relation with enough lifts would yield a root or factor. [Lean comparison](single-quadratic-count.md#comparison-with-the-finite-subspace-identity-in-grh-lean) · [Extractor](check_auxiliary_relation.py) | Construct the relation from public inputs and prove its divisibility. |
| Tensor contraction and masks | The root predicate has a small circuit. Dense elimination is expensive. A weak mask predictor already suffices on distinct odd semiprimes. [Circuit](quadratic-chirp.md#a-public-tensor-network-for-the-prefix-query) · [Prediction criterion](quadratic-chirp.md#a-zero-test-using-a-quadratic-boolean-phase) | Give a compact contraction or a predictor with a proved advantage at each modulus. |
| Exponents and square lifts | Several public exponent formulas have negligible mean coverage. A sufficiently accurate quotient interval enables lattice recovery. [Exponent bounds](bounded-quadratic-roots.md#fixed-polynomial-exponents-on-separated-balanced-primes) · [Quotient accuracy](bounded-quadratic-roots.md#square-root-cutoff-for-approximate-quotients) | Prove coverage for a public construction outside the tested families. |

<details>
<summary>Full attempt ledger, including individual tests and sources</summary>

| Approach tried | Established result | What would justify reopening it |
|---|---|---|
| ePrint 2026/3020 | Proposition 2.6 factors any $n$-bit integer by divisor-prefix counts in deterministic $2^{O(n/\sqrt{\log n})}$ time and polynomial space, assuming the stated tensor contraction theorem. Shunia reported the same bound on October 30. The ePrint’s main Theorem 1.1 gives a separate discrete-logarithm bound. [Scope, earlier results and full text](quadratic-chirp.md#comparison-with-eprint-20263020) | A public O(b²)-gate network counts prefix roots with unique witnesses. [Construction](quadratic-chirp.md#a-public-tensor-network-for-the-prefix-query) Its schoolbook square has a [clique minor on the free input bits](quadratic-chirp.md#width-of-dense-elimination-for-the-schoolbook-square), forcing exponential dense messages on wide queries. On distinct odd semiprimes the final Y=1 indicator has rank ≤4 at every cut. A [public exact tensor-train constructor](quadratic-chirp.md#constructing-the-compressed-root-indicator-on-semiprimes) is equivalent to deterministic splitting under the stated bit bounds. [Approximate trains](quadratic-chirp.md#approximation-in-squared-error-suffices-with-a-margin) also suffice if total squared error beats the two-public-root baseline by an inverse-polynomial margin δ. [Subtracting the public roots](quadratic-chirp.md#prefix-search-after-subtracting-the-public-roots) reduces the prefix budget to O(b/δ). With K explicit Walsh characters the [optimal squared-error improvement](quadratic-chirp.md#exact-walsh-approximation-error-for-the-mixed-root-pair) is min(2,4K/2^b). However [2(b−1) targeted signed sums](quadratic-chirp.md#reading-a-mixed-root-with-weight-two-walsh-queries) of weights one and two suffice to read the odd mixed root. A [weak callable predictor on uniform masks](quadratic-chirp.md#a-weak-random-mask-predictor-suffices) for the parity-selected moment also suffices by Goldreich–Levin decoding. For [single moments](quadratic-chirp.md#predicting-a-single-signed-moment), inverse-polynomial signed correlation on nonzero masks suffices without identifying those masks. With a [low-bit-gated quadratic phase](quadratic-chirp.md#a-zero-test-using-a-quadratic-boolean-phase), predicting zero for the full four-root sum with any inverse-polynomial advantage suffices. |
| Odd-root prefix parity | For any odd N with at least two distinct primes, the number of odd roots of 1 after removing 1 is odd. [One parity query per digit](quadratic-chirp.md#odd-root-prefix-parity-on-general-odd-moduli) deterministically gives a proper factor, including for repeated prime factors. | The [earlier lower-half argument](../ellipse_disk_mod8/native_dyadic.md) removes the odd-root filter. The [aligned-prefix decoder](check_lower_half_prefix.py) maintains odd corrected parity in its current block clipped to [0,(N+1)/2). If the midpoint reaches the cutoff, only the left child can contribute. Otherwise the left child is a complete dyadic block, so a single ordinary prefix query selects the next child after correcting for root 1. The [bounded quadratic solver](bounded-quadratic-roots.md#square-root-cutoff-for-approximate-quotients) finishes once the clipped interval contains at most floor(√N) integers, in at most eight blocks of span at most max(1,floor(√N/8)). Halving from size 2^(b−1) gives at most floor(b/2) prefix queries. On the 676 qualifying inputs below 2000, total oracle calls fell from 6055 to 3073. At N=133, [two aligned prefixes](quadratic-chirp.md#separate-local-sign-counts-lose-prefix-parity) have identical per-prime ±1 counts and opposite joint parity. The [existing swap identity](single-quadratic-count.md#swap-symmetry-gives-an-exact-interval-parity-target) gives the same oracle by counting units in the block whose inverses stay there. End-to-end enumeration also split all 676 test inputs in 3073 calls using this formulation. Computing a wide-block parity without scanning remains open. |
| Quadratic floor sums | The [earlier floor-sum audit](../../notes/floorsum_results.md) already gives the adjacent-offset identity. On each aligned block sum floor((x²−1)/N)−floor((x²−2)/N) modulo two. Direct evaluation reproduced all 676 splits and 3073 queries, including blocks containing zero. | A method that aggregates this fixed-target difference without scanning the block. Interchanging x and the quotient k enumerates the same witnesses x²=1+kN. The [fixed-one encoding](fixed-one-window-hardness.md) makes unrestricted aligned-block parity ⊕P-hard under randomized expected-polynomial-time reductions when the number of prime factors grows. |
| Removing a known square scale | Multiplication pulls the target interval back to exactly min(h,N−h,w,N−w) cyclic runs. [Proof and small-scale reduction](single-quadratic-count.md#interval-cost-of-removing-a-known-unit-scale) | For wide intervals and large signed scales, a shortcut must preserve the root count without expanding the entire selector into intervals. |
| Reflection and short exceptional sets | Compare membership of x and N−x on the lower half. If either the agreement or disagreement set has size at most √N poly(log N), the lattice solver evaluates the wide interval exactly. [Criterion and checks](single-quadratic-count.md#wide-intervals-with-a-short-exceptional-set-after-reflection) | The [implemented evaluator](check_lower_half_prefix.py) uses the √N cutoff. It resolved 74,702 of 94,910 small cyclic queries exactly; the other 20,208 returned unresolved. In the 676-input split check, remaining oracle calls fell from 3073 to 2332. At quarter width its [exact coverage over uniform cyclic starts](single-quadratic-count.md#frequency-of-short-reflection-exceptions) is (2 floor(√N)+1)/N for large odd N. A [pointwise combination](single-quadratic-count.md#combining-reflection-evaluable-selectors-at-several-scales) still needs order √N windows for a balanced prefix, even with multiple unit scales. A [polynomial map preserving all roots](single-quadratic-count.md#two-evaluations-classify-polynomial-maps-on-the-roots-of-one) either acts as a constant ±1, identity or negation, or yields a factor at ±1. The [quadratic prefix product](single-quadratic-count.md#quadratic-products-lose-prefix-parity-at-bounded-precision) loses parity even with polynomially many low coefficients modulo N^k at polynomial k. For the full marked product, the first surviving degree modulo a distinct odd semiprime is twice its smallest prime factor. [One full-product evaluation](single-quadratic-count.md#a-single-value-of-the-full-product-splits-a-semiprime) at a Jacobi-selected point returns a factor by gcd. [Prime-power lifting](single-quadratic-count.md#full-product-evaluation-given-an-arbitrary-factorization) gives the reverse reduction on all moduli. [Public normalization](single-quadratic-count.md#normalizing-the-product-gives-the-local-quadratic-characters) leaves the CRT vector of local Legendre signs. One exponent implements it on all units exactly when the prime divisors have matching v₂(p−1). For a sparse polynomial or rational sign formula, [the exponents alone suffice to factor even with error below the reciprocal of the total term count](single-quadratic-count.md#the-exponents-of-a-sparse-sign-polynomial-suffice-to-factor). On distinct odd semiprimes, [weak random-mask prediction](single-quadratic-count.md#weak-predictions-on-jacobi-negative-inputs) of the even mixed root also suffices by Goldreich–Levin decoding. The [ordinary low bit](single-quadratic-count.md#the-low-bit-selects-one-hidden-prime-character) gives one hidden prime’s Legendre character. Tracking which character is selected at successive powers of two supplies the earlier binary-prefix decoder. Its [exact unit-shift correlation](single-quadratic-count.md#exact-shifted-low-bit-correlation-returns-the-complementary-factor) gives the complementary prime; independent sign products have bias of order 1/p. The [unsigned support count](single-quadratic-count.md#counting-consecutive-units-already-contains-the-factors) is affine in the totient for semiprimes; logarithmic-length Schemmel totient queries recover arbitrary factorizations by interpolation. At even lengths, parity alone locates the least prime divisor by binary search; the fixed-point test reduces to factorial coprimality. Efficient public evaluation and an aggregate parity identity remain open. |
| Lean subspace identity | The Gaussian-binomial sum collapses to a kernel dimension. Our quadratic fiber fails the affine midpoint test; a binary prefix can contain exactly three roots. [Comparison](single-quadratic-count.md#comparison-with-the-finite-subspace-identity-in-grh-lean) | A public small kernel testing whether any root has prefix 0000 suffices on distinct odd semiprimes. [Existence reduction](single-quadratic-count.md#existence-alone-on-prefix-0000-suffices-for-a-semiprime-split) · [Same-modulus cost](single-quadratic-count.md#choosing-the-zero-prefix-length-with-more-prime-factors). With auxiliary moduli and variable prefix length, O(log N) decisions recover a root for arbitrary odd N coprime to 3. [Digit reduction](single-quadratic-count.md#recovering-a-root-by-changing-the-query-modulus) |
| Divisibility versus size; proposed CM valuation | Chebyshev's binomial argument bounds a product of primes by a binomial coefficient. The Howgrave–Graham step forces an integer auxiliary value to vanish when its absolute value is smaller than its known divisor. The Lean kernel identity above is an exact subspace sum. | CM proposal remains unspecified. To test it, give a public auxiliary family, a proved divisor at the unknown root, and a coefficient-size bound on the proposed interval. Compare the certified interval at polynomial construction cost. In [the one-curve exponent](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/src/New/Derivatives/FormalGroup/Exponent.lean), leastFlatDegree is p+1 for inert p and 2 for the ramified p=d. The inert coefficient at p+1 is a unit in the normalized correction series. This is a support threshold for that component. Choosing d to hit the ramified case makes gcd(d,N) available directly. The [derivative divisibility bound](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/src/New/Derivatives/Vacuum/Divisibility.lean) concerns scaled jets of CM standard data; transferring it to integer auxiliary values at modular roots remains open. For f(T)=(A+T)²−y and known N, first check whether the normalized candidate belongs to ℤ[T,f(T)/N]. If so, [CHHS, Theorem 2](https://arxiv.org/pdf/1605.08065) already precludes a nonzero candidate uniformly smaller than one on a real interval centered at zero of radius greater than 2√N. For odd N, unit squares, and min(m,1+deg H) at most the smallest prime factor, an integer polynomial divisible by N^m on every integer lift necessarily belongs to (N,f)^m. Even one opposite sign pair suffices given s=min(m,1+deg H) consecutive lifts in each class. At any multiplicity, an explicit H outside the standard ideal with sufficient lifts of just one sign yields a root or factor by [coefficient extraction](bounded-quadratic-roots.md#extracting-a-one-sided-relation-at-arbitrary-multiplicity). [Circuit reduction](bounded-quadratic-roots.md#evaluating-a-compressed-auxiliary-polynomial) covers compact division-free H at polynomial multiplicity, even with exponential degree. [Division gates](bounded-quadratic-roots.md#division-gates-and-the-quadratic-norm) admit unit inversion; a nonunit with nonzero base residue gives a root or factor. [Extractor](check_auxiliary_relation.py) checked on 120 planted root relations, 120 planted factor relations and 48 standard-ideal controls. [Proof](bounded-quadratic-roots.md#two-opposite-root-classes-already-suffice) For standard polynomial-degree integer shifts even an integer-grid bound has a [finite-difference obstruction](../ellipse_aggregate/native_cap.md#small-root-certificates-on-the-whole-disk). |
| Public power denominator | For D=(X+c)^(N−1)−1, X²=y and uniform c, the norm hits either prime of N=pq with probability at most 2 gcd(p−1,q−1)(1/p+1/q). [Analysis and checks](bounded-quadratic-roots.md#a-public-power-denominator) | For separated balanced prime ranges the [mean hit rate](bounded-quadratic-roots.md#average-coverage-for-separated-balanced-primes) is O(log³ N/√N). On uniform unit squares a polynomial-size list of predetermined shifts also has negligible mean coverage. Even [target-dependent rational shifts](bounded-quadratic-roots.md#target-dependent-rational-shifts) of polylogarithmic degree have negligible average coverage under the stated denominator hypothesis. [Monomial shifts](bounded-quadratic-roots.md#monomial-shifts-of-arbitrary-degree) have negligible mean coverage at arbitrary degree by counting distinct solution ratios. For an [affine power shift](bounded-quadratic-roots.md#the-exceptional-value-for-an-affine-power-shift), gcd((a y^k)²−y,N) captures all exceptional hits; a=1 maximizes its root-or-factor success on uniform unit squares. A [bounded missing cofactor](bounded-quadratic-roots.md#completing-an-exponent-that-covers-one-hidden-prime) at one prime gives a direct split with probability at least 1/2 after exponent completion. A [fixed polynomial exponent](bounded-quadratic-roots.md#fixed-polynomial-exponents-on-separated-balanced-primes) has mean scalar hit rate at most N^(−1/2+o(1)); the linked earlier worst-case result covers larger length-indexed menus. The [rounded square-root estimate for φ(N)](bounded-quadratic-roots.md#estimating-the-exponent-from-the-square-root-of-n) also has mean coverage at most N^(−1/2+o(1)) on separated balanced primes. For primes drawn from the [same interval](bounded-quadratic-roots.md#balanced-primes-in-the-same-interval), the best mean exponent among these offsets is N^(−1/4+o(1)), attained by offset −1 for group-order coverage. For that offset, [removing exact totient hits](bounded-quadratic-roots.md#removing-the-exact-totient-hits) leaves mean coverage N^(−1/2+o(1)). Constructing a general exponent remains open. |
| Ternary decoder with the existing short-root solver | For a surviving class up to sign modulo D, write x=r+Dt for each sign representative r. If floor((B-1)/D) is within the [lattice solver's bound](bounded-quadratic-roots.md), its monic quadratic routine recovers the root directly for any unit square y by dividing (r+Dt)²−y by D² modulo N. Here B is the decoder's power-of-two cutoff and D is coprime to N. | The [decoder](check_prefix_root_recovery.py) now uses this cutoff. On all 181 unit squares across its six test moduli, total prefix queries fell from 1760 to 1309 with the lattice cutoff, then to 1152 by inferring the third child after two negative answers. The three signed children partition the occupied parent, so each refinement needs at most two queries. The first wide prefix query still needs an evaluator. Revisit if a method covers those wide intervals without a factorization. |
| Binary root recovery with even query moduli | For any odd N>1 and any square y, a root below B exists in ±1 mod 4: of h and N−h one is odd (take 0≤h<N). For an occupied signed class ±a mod D, D a power of two at least 4, its two children are ±a and ±(a+D) mod 2D. Test the first by imposing x²=a² mod 4D alongside x²=y mod N using CRT and the same cutoff B. For odd x,a one of x−a,x+a is exactly 2 mod 4, so their product vanishes mod 4D exactly when the other is divisible by 2D. A negative answer selects the second child. | One query per refinement, followed by the existing short-root solver. Requires an evaluator on even moduli 4DN. [Binary decoder](check_prefix_root_recovery.py) verified on all 6176 square residues for odd N from 3 through 255, including nonunits. The wide-query evaluator remains open. |
| Probabilistic binary branch choice | Inverse-polynomial total probability on occupied leaves suffices for verified randomized recovery. A single occupied path of inverse-polynomial probability also permits deterministic search by pruning low-probability prefixes. [Bounds](single-quadratic-count.md#a-probability-bound-sufficient-for-binary-root-recovery) | Square blinding reduces the unit case to mean success at each fixed N. A K-valued target summary gives mean success at most O(K/N^(3/5)) on distinct odd semiprimes with the current cutoff. [Counting argument](single-quadratic-count.md#how-much-target-information-must-reach-the-leaf-selector) A sufficiently accurate public predictor remains open. |
| Skipping initial ternary digits using extra representatives | At N=77 and cutoff B=128, exhaustive enumeration of 0≤x<128 shows that the classes ±1, ±2, ±4 modulo 9 respectively miss the unit squares 4, 16, 9. Thus no first child chosen from N alone always works. | Enlarging the cutoff to DN makes any prescribed class modulo D=3ʲ feasible by CRT, but leaves exactly N candidates in that progression. This shortcut alone gives no interval shrinkage. Even (N, y mod 9) is insufficient. For N=205, B=256, targets 4 and 139 agree modulo 9. Their complete root lists below B are {2,43,162,203,207,248} and {37,78,127,168,242}, giving disjoint admissible branches {±2,±4} and {±1}. A choice using the full y remains open. |
| Clipped inverse involution | Exact binary nullity formula. Signed edges give one kernel basis vector per root over F₃, still one column per candidate. [Signed construction](single-quadratic-count.md#removing-two-cycle-kernel-vectors-for-the-existence-test) The unsigned binary version has one column per interval element; squaring recovers the prior inverse-pair count. [Derivation](single-quadratic-count.md#kernel-dimension-for-a-clipped-inverse-involution) | A query-dependent kernel with efficiently computable entries. A two-dimensional cosine determinant gives the fixed-cutoff sign, but its determinant has rational degree φ(N)/4. [Semiprime determinant](single-quadratic-count.md#a-two-dimensional-quarter-determinant-over-a-large-number-field) · [General odd case](single-quadratic-count.md#extending-the-quarter-determinant-to-any-odd-modulus) · [Recovering the pair count from traces](single-quadratic-count.md#recovering-the-missing-zeroth-trace-from-a-pair-count-bound). Shared binary dot products across all unit squares and half-window translations require full column rank. [Rank proof](single-quadratic-count.md#rank-of-the-translated-window-answers-across-square-inputs). Per-query random error permits a short vector; computing its bucket parities is open. [Randomized summary](single-quadratic-count.md#randomized-linear-summaries-for-translated-windows) |
| Window and modulus symmetries | Binary prefixes handle the cutoff. Translation solves unit-scale quarter parity when four divides the modulus; doubling an odd modulus preserves its hard bit. [Results](single-quadratic-count.md#binary-prefixes-isolate-the-interval-condition) | For distinct odd semiprimes it suffices to evaluate root parity on the single prefix 000. [Three-bit reduction](single-quadratic-count.md#a-single-public-binary-prefix-suffices-on-distinct-odd-semiprimes) A balanced split of the free bits has full rank for the pointwise phase; a single requested coefficient has rank at most two. [Split proof](single-quadratic-count.md#splitting-the-free-bits-of-the-000-prefix) Computing its parity remains open. |
| Salié sums and prediction | Exact and noisy decoders exist. A square-only sign predictor with inverse-polynomial advantage suffices on distinct odd semiprimes. Public direct summation still scans the units. [Sign reduction](salie-quarter.md#a-square-only-sign-predictor-needs-any-nonnegligible-advantage) | An estimator with a runtime or advantage guarantee on unfactored inputs. |
| Public features | Interval tables, inverse bins, sparse phase fits and fixed shifted Jacobi probes have model-specific bounds. Held-out square-only scoring needs no factors. An inverse-polynomial advantage on the sampled-root label suffices for a split at any odd modulus with at least two distinct prime factors. [Reduction](salie-quarter.md#distinct-prime-dependence-of-two-sign-reductions). The advantage itself is impossible on families with ω(N) growing faster than log log N. [Information limit](salie-quarter.md#information-limit-for-the-sampled-root-label-at-many-prime-factors) [Scoring method](salie-quarter.md#public-labels-for-square-only-learning-and-held-out-scoring) | A feature outside the recorded bound with reproducible held-out advantage. |
| Individual square witnesses | The best fixed L-level list for distinct odd semiprimes has hit rate Θ(√(L/N)) for 1≤L≤N. Choosing among K such lists gives at most O(√(KL/N)) for KL≤N. Affine selectors and bounded-degree polynomial lift menus have negligible coverage under the stated size bounds. [Coverage proofs](salie-quarter.md#coverage-of-searching-integer-square-lifts) | A selector outside those families with a coverage argument. |
| Approximate square-lift quotient | A nonzero root has a representative in the upper half by changing sign if needed. Given a predicted interval [a,b] containing its quotient k=(x²−y)/N, restrict x to the upper half and to y+aN≤x²≤y+bN. The integer endpoints differ by at most b−a since their sum is at least N. The [shifted quadratic solver](bounded_quadratic_roots.py) therefore suffices for b−a≤X with the current X of order N^(2/5). Checked containment on all 5858 upper-half representatives for N=35,77,205,1001,10403 using intervals supplied from the true quotient. | The quotient routine now splits wider intervals into square-root-scale blocks and adjusts lattice rank per block. The [variable-rank bound](bounded-quadratic-roots.md#square-root-cutoff-for-approximate-quotients) permits width √N times a fixed polylogarithmic factor in polynomial bit time. Open: predict such an interval from (N,y) with inverse-polylogarithmic coverage on uniform unit squares at each modulus. |

</details>

For each proposed experiment, check the closest row and its linked proof first. Record the changed assumption, the result, and what remains open in that row. Add a row when the mathematical mechanism changes. Detailed proofs and runs belong in the linked notes.

## Priorities

1. **General input — guide a single descent.** At each visited interval containing a mixed root, selecting any occupied child suffices until the certified local algorithm can finish. Report the bit cost and the probability of reaching such a terminal interval on the given input. Exact translated half-window parities and signed disk counts remain sufficient oracles for factoring. Two arbitrary translated half-windows can already recover an adversarial subset count on a fully factored squarefree input. [Fixed-one counting bound](fixed-one-window-hardness.md) · [Fixed-window reduction](fixed-window-split.md) · [Common discriminant](fixed-discriminant-split.md) · [Cyclic class encoding](cyclic-class-queries.md)
2. **General input: evaluate the one-sided quadratic gap.** One randomized comparison between two public counts on a bounded ten-coordinate polytope with one rank-two quadratic equation supplies each sampled digit. The reduction includes repeated factors and complete recursive factorization. The independent audit charges $O(n^4)$ comparisons per constant-success round under the conservative sampler, where $n=\lceil\log_2(N+1)\rceil$. The missing step is a polynomial-bit evaluator resolving an additive gap of order $N$ against an ambient count of order $N^3$. [Count reduction](single-quadratic-count.md) · [Independent audit](single-quadratic-audit.md)
3. **General exact control: keep the unscaled fixed window.** Deterministic bisection uses the parity of mixed roots of $u^2=1\pmod N$ in translated half-windows. Signed disk counts modulo 4 realize the same queries at one cutoff and discriminant. Exact evaluation for arbitrary affine images is #P-hard even when the modulus factorization is supplied, so affine isolation is a reduction tool rather than a plausible generic evaluator. The hardness proof leaves the unscaled and doubling-only query families open. [Fixed window](fixed-window-split.md) · [Common discriminant](fixed-discriminant-split.md) · [Affine hardness](affine-root-hardness.md)
4. **Balanced input: retain the fixed absolute moment as a control.** The implemented hybrid uses roots modulo the public discriminant and tangent batching. It computes the exact scalar with expected $N^{2/5+o(1)}$ bit cost. The 36-bit control has trace 69,529,082 and divisor 254,119. The bound concerns the scalar and remains larger than the complexity of established general factoring algorithms. Further geometric tuning is a reference-evaluator track. [Progression evaluator](discriminant-progressions.md) · [Tangent hybrid](tangent-progressions.md) Direct floor reciprocity still takes $\Theta(N^{1/2}\Delta^{1/4})$ terms in the generic branch. Theta, Hecke and finite Poisson transforms preserve the hidden slopes or the high coefficient. These are verified boundary results for future global transforms. [Tangent hybrid](tangent-progressions.md) · [Floor reciprocity](fixed-cap-carries.md) · [Theta and Poisson audit](theta-hecke-transform.md)
5. **Test partial information before requiring exact output.** The quarter-window reduction splits inputs with exactly two distinct prime divisors without adaptive queries. A lattice finishes from a bounded interval or progression, so a fixed-precision evaluator can target just enough bits to narrow a root to $N^{1/2-\varepsilon}$ candidates. Uniformly chosen windows of this size hit mixed roots with exponentially small probability. A candidate must explain how it obtains the partial coordinate from the public input. [Quarter queries](nonadaptive-quarter.md) · [Small-root decoder](bounded-quadratic-roots.md)

A direct lattice-block evaluator now computes central shifted-window parity in $\sqrt N\operatorname{poly}(\log N)$ bit operations. It improves the direct reference exponent for this scalar and still covers a power-of-$N$ number of blocks. [Lattice block evaluator](lattice-window.md)

For any number of distinct odd prime divisors, nonadaptive affine isolation takes $O(\log N)$ weighted queries, or $O((\log N)^3)$ unweighted modulo-4 queries, with constant success probability. These are alternatives when a candidate evaluator can process a batch more cheaply than adaptive queries. [Affine isolation](affine-pair-bound.md) · [Unweighted reconstruction](affine-parity.md)

The exact arbitrary-affine window problem should not be used as the native evaluator target. A parsimonious reduction from counting Subset Sum makes it #P-hard, and its parity is $\oplus$P-hard, even for a square-free modulus whose complete factorization is supplied. The construction scales roots of unity before applying one cyclic half-window. It does not cover the deterministic unscaled family, powers-of-two scaling alone, or the one-sided gap comparison. [Proof and exhaustive checker](affine-root-hardness.md)

On inputs with two distinct prime divisors, an inverse-polynomial prediction advantage on the scaled quarter-window bit also suffices. Fourier localization replaces exact bit reconstruction in that setting. [Weak prediction reduction](quarter-fourier.md)

## Approximate counts and analytic targets

The general odd-input reduction also works with a one-bit gap test on ordinary quadratic counts in a fixed-dimensional domain. The inverse phase modulo $N^2$ gives exact periods for all nonstationary blocks. A lower-input interval isolates a mixed root, and a second affine interval keeps the nonstationary variation small. On a good trial, the gap bit has a constant-size Fourier coefficient at the hidden frequency. Repeated prime factors are included. [Input isolation](square-input-isolation.md) · [Affine interval filter](affine-interval-variance.md) · [One-bit comparison](count-comparison.md) · [Single quadratic count](single-quadratic-count.md)

For inputs with exactly two prime divisors, a constant-precision normalized Salié or square-modulus Kloosterman evaluation would also suffice. One signed phase-interval sum per scale preserves the hidden frequency. Single-term sampling has high variance both before and after grouping by phase, so this route needs aggregation across distinct phase values. [Salié sum](salie-quarter.md) · [Square-modulus sum](square-kloosterman.md) · [Signed interval](salie-phase-bins.md) · [Grouped variance](salie-grouped-variance.md)

The Fourier decoder reuses one sample pool across its interval search. It recovered planted noisy signals on inputs up to 36 bits. The public predictor tests found no clear signal for the specified adaptive exponent rules or for the carry and Euclidean feature models on held-out moduli. [Decoder and calibration](quarter-fourier.md) · [Exponent screen](adaptive-exponent-screen.md) · [Held-out feature screen](carry-feature-screen.md)

## Native evaluator audit for the complete sums

Distinguish the summation modulus $M$ from the integer $N$ to factor. The older repo studies pure cubic Weyl sums $\sum_xe_N(ax^3)$ at ordinary modulus $N$. Its nine-value reduction for split semiprimes assumes access to approximate sum values. The small-scale target here uses the fixed phases $P_3(x)=3x-x^3$ and $P_4(x)=x^4-2x^2$ at $M=N^2$. Classical stationary formulas give direct local evaluations for known prime powers. Hiary's fast cubic method for shorter, small-cubic-coefficient sums does not cover the coefficients at the full period length. [Older cubic reduction](../../notes/analytic_results.md#4-reduction-c3-complete-cubic-weyl-sums-mod-n) · [Prime-power stationary phase](https://doi.org/10.4064/aa-80-1-1-48) · [Hiary's cubic method](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n2-p04-p.pdf)

For an arbitrary odd square $M=B^2$ and unit scale $t$, writing $x=a+By$ gives a direct evaluation from $M$ alone. Sum complete upper-digit blocks first. Exactly those $a\bmod B$ with $P'(a)=0\pmod B$ contribute, each with normalized phase $e_M(tP(a))$. Scan these derivative residues and cache a histogram of exact phase exponents. No factorization or lifting is needed. For the cubic simplified derivative test remove the public prime 3. At ordinary nonsquare composite moduli the implementation uses literal symmetry-paired summation. [Native phase evaluator](native_phase_evaluator.py)

If $M=p^k$ with $k\ge2$, exact perfect-power recognition and primality give the prime publicly. For even $k$ the local critical points $\pm1$ for cubic and $0,\pm1$ for quartic directly give the normalized terms. For odd $k=2r+1$ and $r\ge1$, Taylor expansion in a stationary class has only the quadratic term after the constant, with coefficient $p^{2r}tP''(a)/2$. The remaining local Gauss factor after normalization is $\epsilon_p(tP''(a)/2\mid p)$. The critical roots and their values remain public. This is a polynomial-bit evaluator on these nondegenerate perfect-power branches. The general odd square case still uses $B$ derivative checks; the lattice cache above retains a better worst-case exponent.

The evaluator matched 60 literal sums across ordinary moduli, square moduli, and prime powers. It used two cached phases for both polynomials on a public 90-bit prime power. On $N=11009$, $M=N^2$, the derivative scan used 11,009 exact checks and produced four weighted phases in approximately 0.001–0.002 seconds of setup. The earlier Python lattice cache on the same control took about 1.21 seconds on this run. The scan also prepared four phases at $N=471311$ in about 0.068 seconds. These are measured small-input comparisons. [Evaluator and tests](native_phase_evaluator.py)

On inputs with two prime-power components, averages of the magnitude and squared magnitude over long scale windows now have native polynomial-bit evaluators. The windows can lie entirely within the small-scale range when they have length $N/\operatorname{poly}(\log N)$ or more. An unusually low mixed line is found by an ordinary quadratic equation and gives a factor. Otherwise a public diagonal sum is accurate to inverse-polynomial additive error on those windows. [Window evaluator and complexity](coarse-phase-window.md)

Multiplying the same window by an exponential at any supplied frequency gives a native test of a translated band. Certified quadratic lattice blocks recover a factor if that band contains a mixed line. On balanced primes, even all rational centers of polynomially bounded denominator cover only an exponentially small fraction of inputs. Selecting a productive center from the arithmetic of $N$ remains open. [Modulated window and coverage bound](modulated-phase-window.md)

Scales $t_0+Nj$ fold those bands to modulus $N$. A native window now needs only $\sqrt N/\operatorname{poly}(\log N)$ progression indices for polynomial-bit evaluation, with scales outside the earlier $2N$ range. Complete folded coverage still costs $\Theta(\sqrt N)$ lattice blocks. The center audit records the older geometric shortlist, predictor screens, and scope of arithmetic centers from near-rational factor ratios. [Bandwidth and center audit](bandwidth-center-audit.md)

Complete quadratic weighting gives a separate native family when the outer quadratic coefficient is a multiple of $N$. At inverse-polynomial accuracy it evaluates the actual all-scale raw cubic or quartic on squarefree semiprimes, or finds a factor. Unit-coefficient weighted sums can preserve the point magnitude. Five centered literal squared-quartic chirps recover that magnitude even with repeated and imbalanced components. [Quadratic weighting](quadratic-chirp.md)

### Variance after subtracting the public quartic terms

For distinct odd primes $N=pq$, subtract $1+4e_M(-t)$ from the normalized quartic using the Gaussian completion below. The remaining contribution $R(t)$ is the average of $Z_s=e_M(-s^2/(4t)-s-t)(g_M(s)-N)$ over uniform $s\bmod M$, with $Z_s=0$ outside $1<\gcd(s,N)<N$. Its magnitude is at most four by the CRT product. At gcd $p$, the quadratic Gauss factor is $N\sqrt p$ times a signed fourth root of unity, with signs balanced. At gcd $p^2$ it is $Np$. The corresponding probabilities are $(p-1)(1-1/q)/p^2$ and $(1-1/q)/p^2$. The symmetric $q$ cases give the exact second moment
$$\mathbb E|Z_s|^2=4N^2(1-1/p)(1-1/q).$$
Thus independent uniform summand sampling needs order $N^2$ samples for constant squared error on balanced semiprimes. Optimal one-term importance sampling still has second moment at least $(\mathbb E|Z_s|)^2=\Omega(N^{3/2})$ there. This bound follows from Cauchy–Schwarz and the gcd-$p$ terms alone. Both bounds apply at small unit scales because the scale changes only the phase of each summand. They concern independent sampling after subtracting the public terms. Analytic aggregation across the remaining indices is open. The formulas matched five direct controls. [Sampling diagnostic](quartic_sampling_check.py)

## Degree-eight benchmark and one reciprocal quotient range

The smooth upper-digit moment uses $P_8(t)=B_8(t)/B_8(0)=1-20h^2-40h^3-30h^4$, where $h=t(1-t)$. Average $P_8(z/N)$ over the lifts of each unit lower digit $a$ in the isolation window and subtract the two public stationary blocks. For $d=\gcd(a^2-c_0^2,N)$ the upper digits run through $s+d\mathbb Z$ with multiplicity $d$. Bernoulli multiplication gives the exact block average $(d/N)^8P_8(s/d)$. The remaining stationary block on a singleton trial contributes $P_8(((z_0+2uj)\bmod N)/N)$. [Benchmark](bernoulli_moment.py) · [Isolation](affine-pair-bound.md)

The local sum of eighth-power weights at $p^e$ is at most $2/(1-p^{-7})$ by the valuation counts in the input-isolation proof. Write $Q=2^{\omega(N)}$. Subtract the $Q$ stationary weights of one and average over the translated window. The expected supremum of the remaining signal is at most $(wQ/N)/1457$, using $\sum_{p\ge3}p^{-7}\le1/1458$. At the isolation width $wQ/N\le 1/8192$, Markov's inequality leaves a constant probability of a singleton with remainder at most $1/64$. A singleton in a width-one window has zero remainder. The Fourier series of $P_8$ gives $\|P_8-\cos(2\pi\cdot)\|_\infty<1/96$. With a $1/64$ comparison gap about zero, the bit can disagree with the cosine sign only on $|\cos|<1/24$. This union of two arcs occupies at most $N/24+2$ digits. The clean sign has coefficient $2\cos(\pi/(2N))/(N\sin(\pi/N))$ at frequency $2u$. The corrupted coefficient remains above $1/4$ for $N\ge15$. The query uses a fixed number of quadratic counts because a $z^k$ weight can be counted by adding $k$ variables in $[0,z)$. [Local valuation counts](square-input-isolation.md) · [Fourier recovery](quarter-fourier.md)

For the reciprocal benchmark let $M=N^2$, $A=(c_0+Nj)^2\bmod M$, and $I=[L,H)$ be one interval of centered denominators with the same nearest quotient $q$. Inverse reciprocity rewrites
$$e_M(A/x)=e_{|x|}(-\operatorname{sgn}(x)A\overline M)\,e^{2\pi i A/(Mx)}.$$
Omitting the smooth correction over the centered range costs $O(\log N/N)$ in the normalized sum. Within the bin, $r=M-q|x|$ runs in a progression and a second inverse reciprocity step replaces the reciprocal modulus by $|r|$ when $q$ is a unit. Recursing on each remaining modulus individually retains the cost of visiting its denominator. [Reciprocity checks and evaluator](reciprocal_range.py)

The prototype evaluates the whole bin at once in the original coordinate. For each unit lower digit $a\in W$, put $b(a)=1-c_0^2/a^2\bmod N$ and $Y_a=\{y:L\le a+Ny<H\}$. The normalized $j$-signal has coefficient
$$ e_M(a+c_0^2/a)\,\frac1N\sum_{y\in Y_a} e_N(b(a)y) $$
at the distinct frequency $2c_0/a\bmod N$. This gives the exact scan of $w$ lower digits and removes the upper-lift enumeration. For $b\ne0$, the finite geometric sum divided by $N$ has magnitude at most $1/(2|b|_N)$. Each derivative value has at most $Q$ preimages since it specifies one unit square. By orthogonality in $j$, truncating to $|b|_N\le K$ thus has mean squared error at most $wQ/(2NK)$ over uniform translations of $W$ and uniform $j$, at the actual bin endpoints. The stored spectrum serves every query digit. A fixed macroscopic interval retains the stationary coefficient with magnitude $|Y_a|/N=|I|/M+O(1/N)$.

The truncated evaluator generates the retained digits by solving the $2K+1$ public congruences $(1-b)a^2=c_0^2\pmod N$, skipping nonunit coefficients. The same certified windows of size $\Theta(\sqrt N)$ used for mixed-root parity solve these general monic quadratics. Its preprocessing costs $O((K+1)(1+w/\sqrt N)\operatorname{poly}(\log N))$ bit operations, including empty blocks. Each subsequent digit uses only the retained coefficients. Fixed accuracy permits a fixed $K$ at the isolation width. Central windows still require exponentially many blocks in the bit length. [Certified block solver](lattice-window.md)

The degree-eight control recovered a verified divisor on six synthetic singleton windows, including repeated factors. On the $N=1575$ fixture it used 22 progression weights in place of 34,650 direct lift weights per query. The bin diagnostic matched 90 literal sums against both reciprocity steps, checked the spectrum by Parseval, and compared the truncated solver with a full lower-digit scan. At $N=471311$ and width 3682, 688 lattice blocks retained one coefficient, with RMS truncation error $0.004342$. These figures measure work units and approximation error on controls. [Moment benchmark](bernoulli_moment.py) · [Bin benchmark](reciprocal_range.py)

On the 36-bit control $N=38942974393$, the positive $q=2$ bin at start 12391793379 and width 131072 used 96 lattice blocks and retained one coefficient at $K=8$. The lower-digit scan took about 1.09 seconds and the truncated evaluation about 0.10 seconds in a run with FLINT. The normalized RMS truncation error was $5.61\times 10^{-6}$. The fixture uses known factors to place a singleton window. The evaluators take only the public window parameters. SymPy's Python LLL backend failed an internal assertion on one basis in this run. To use the FLINT backend, run the following from this directory.

```sh
uv run --no-project --with sympy --with python-flint==0.9.0 python reciprocal_range.py 38942974393 --start 12391793379 --width 131072
```

## Recovering a factor from the full stationary magnitude

Let $M=N^2=\prod_i q_i$, where $q_i$ are the complete prime-power components, and let $e_i$ be the CRT idempotents modulo $M$. For unit $t$, stationary phase gives the full normalized Kloosterman sum
$$F(t)=K_M(1,t^2)/N=\sum_{u^2=1\bmod M}e_M(2ut)=\prod_i2\cos(4\pi e_i t/M).$$
The product extends the signal to all $t$. A proper $\gcd(t,N)$ already splits the input. At the $1/N$ fraction where $t\equiv0\pmod N$, using zero in the transformed signal changes each Fourier coefficient by at most $O(\log N/N)$. [Stationary-phase identity](square-kloosterman.md)

Use the smooth transform $H(t)=\log(1+|F(t)|)$. On uniform $t\bmod M$, put $C_i=\cos(8\pi e_it/M)$ and $X_i=\frac12\log(2+2C_i)$. The $X_i$ are independent, and $\mathbb E X_i=\log 2/q_i$ by taking absolute values in the product of $1+e_{q_i}(r)$ over $r\bmod q_i$. Their variances are bounded below and their centered fourth moments bounded above by absolute constants. In fact each of $C_i\ge1/2$ and $C_i\le-1/2$ contains a constant fraction of the odd grid. Also $|2\cos(2\pi r/q_i)|\ge2/q_i$, and counting grid points near the two cosine zeros gives $\Pr(X_i<-s)\le(3/2)e^{-s}$ for $s\ge0$. These estimates are uniform in the prime powers.

Fix $i$ and write $S=\sum_{k\ne i}X_k$. If $Y=S-\mathbb ES$ and $\sigma^2=\mathbb EY^2$, independence and the fourth-moment bounds give $\mathbb EY^4\le C\sigma^4$ for an absolute $C$. Hölder gives $\mathbb E|Y|\ge\sigma/\sqrt C$. Since $\mathbb E Y=0$, Cauchy–Schwarz then gives $\Pr(Y>0)\ge1/(4C)$. Hence $\Pr(S\ge0)$ is bounded below. For fixed $S$, $H=\log(1+e^{S+X_i})$ is increasing in $C_i$. When $S\ge0$, its values on the two bands differ by at least $\log((1+\sqrt3)/2)$. The independent-copy formula for covariance now gives $\mathbb E[H C_i]\ge c$ for an absolute $c>0$. This is a real Fourier coefficient of $H$ at $4e_i$, and $\gcd(4e_i,N)=N/\sqrt{q_i}$ is proper whenever the input has at least two distinct prime divisors.

The transform is 1-Lipschitz in the trace magnitude and is $O(\log N)$ in size. A sufficiently small constant RMS error in the normalized magnitude therefore leaves an inverse-polynomial heavy coefficient after rescaling and clipping. The sampled Fourier decoder works directly on uniform $t$ and can verify factors by gcd. Even one-bit magnitude comparisons suffice. Choose a public uniform threshold on a constant-mesh grid for $H$ and test the corresponding threshold $e^h-1$ on $|F|$. The mean answer approximates rescaled $H$, and a constant raw additive gap perturbs it only over an interval of thresholds of constant length. No lower-digit isolation window is needed. With factors supplied the complete trace is a product of $\omega(N)$ cosines and takes polynomial bit time at the required precision. Computing its magnitude without factors remains open. [Fourier recovery](quarter-fourier.md)

The diagnostic verified the product identity on seven synthetic grids up to 50,625 points and checked 18 literal square-modulus Kloosterman sums. Quantizing the raw trace to a grid of step $1/64$ preserved the predicted nonunit coefficients. Dense Fourier recovery using the quantized values found a proper divisor on all six grids where it was run. Known prime powers generated the controls. [Diagnostic](stationary_log.py)

### A fixed comparison and an order-only comparison

Two weaker one-bit promises suffice. At uniform unit $t$ compare $|F(t)|$ to $1$, with either answer allowed when $|\log|F(t)||\le\varepsilon$ for a sufficiently small absolute $\varepsilon>0$. Alternatively compare $|F(2t)|$ to $|F(t)|$, allowing either answer when the ratio lies in $[e^{-\varepsilon},e^{\varepsilon}]$. Away from the respective gap the answer is $1$ on the larger side and $0$ on the smaller side. Here $F=K_{N^2}(1,t^2)/N$ on units as above. Neither comparator needs varying thresholds. [Comparison diagnostic](stationary_threshold.py)

Let $k=\omega(N)\ge2$. For the fixed comparison set $S=\sum_i X_i=\log|F|$ and $\mu=\mathbb E S$. Since $q_i\ge p_i^2$, $0\le\mu=\log2\sum_i1/q_i=O(1)$. Write $Y=S-\mu$. The moment bounds above give $\operatorname{Var}Y\asymp k$ and $\mathbb E Y^4=O(k^2)$, so $\mathbb E Y_-=\mathbb E|Y|/2\gg\sqrt k$. For any admissible bit $B$, the gap promise gives
$$\mathbb E[YB]=\mathbb E[(\mu-S)(1-B)]\ge \mathbb E Y_- -\mu-2\varepsilon.$$
This is $\Omega(\sqrt k)$ for large $k$. For bounded $k$, on the event that every local $|2\cos|\le1/2$, the bit is zero and the contribution to the right-hand expectation is uniformly positive. Each such local band has probability bounded below because the odd grid has size at least $9$. The only possible negative contribution is at most $\varepsilon$ from the gap. Choosing $\varepsilon$ small enough gives the same bound for bounded $k$.

The fixed threshold also allows the explicit gap $\varepsilon=1/4$ after trial division through 31. Then $q_i\ge37^2$ and $\mu\le(\log2)(\pi^2/8-1)<1/6$. Improve the lower bound on the covariance to $\mathbb E[(-\varepsilon-S)_+]-\varepsilon\Pr(\mu\le S\le\varepsilon)$. By Jensen the first term is at least $\mathbb E[(-a-X_i)_+]$ for any $i$, with $a=\varepsilon+\sum_{j\ne i}\mathbb E X_j\le5/12$. The continuous log-cosine lower tail at $u\ge0$ is $(2/\pi)\arcsin(e^{-u}/2)\ge e^{-u}/\pi$. The grid changes that probability by at most $2/q_i$. Integrate over $u\in[a,a+3]$ to get a lower bound $e^{-a}(1-e^{-3})/\pi-6/q_i>0.19$. The continuous log-cosine density is increasing up to $\log2$, so any interval of width $1/4$ has mass at most $(2/\pi)\arccos(e^{-1/4})<1/2$. With at most $4/q_i$ grid discrepancy, conditioning on the other components bounds the covariance loss by less than $0.127$. This uniform positive bound and the large-$k$ bound together give $\Omega(\sqrt k)$. In raw normalized units the smaller symmetric gap $[0.8,1.2]$ is contained in the proved band. For the original unnormalized sum a comparison with a gap of $\pm N/5$ around $N$ therefore suffices.

For the order comparison take $S=\sum_i(X_i(2t)-X_i(t))$ and $\mu=0$. Doubling permutes each odd grid, so the local differences are centered. Their fourth moments are uniformly bounded and their variances uniformly positive. For large $q_i$, two fixed angle sectors on which the differences are separated give the variance bound. On the remaining finite grids the differences are nonconstant, since the local cosine magnitudes at grid indices $1$ and $2$ differ for odd $q_i\ge9$. In this case $\mathbb E[SB]\ge\mathbb E S_+-\varepsilon=\Omega(\sqrt k)$ for sufficiently small absolute $\varepsilon$. These bounds allow adversarial choices at every ambiguous input.

For either comparison, changing the bit at an additional fraction $\delta$ of uniform inputs changes the total covariance by at most $\sqrt{\delta\operatorname{Var}S}=O(\sqrt{\delta k})$. Thus a sufficiently small absolute error rate away from the gap is also allowed.

In either case some centered local variable has covariance $\Omega(1/\sqrt k)$ with the bit. Its harmonics can be truncated uniformly on the odd grids. For $X_i$ use the first $D$ terms of $\Re\sum_{h\ge1}(-1)^{h-1}e_M(4h e_i t)/h$. With $Z=|2\cos(4\pi e_i t/M)|$, the Abel tail has magnitude at most $2/((D+1)Z)$. On $Z\ge1/D$, the bound $\Pr(Z\le z)\le(3/2)z$ gives $\mathbb E[Z^{-2}\mathbf 1_{Z\ge1/D}]=O(D)$. On the remaining event the fourth-moment tail estimate for $\log Z$, or direct integration of its exponential tail, gives squared error $O(\log^2(D+2)/D)$. The same error order holds for the difference under doubling, since doubling permutes the grid. Thus a polynomial choice of $D$ in $k$ leaves covariance $\Omega(1/\sqrt k)$ with the truncation. Its Fourier coefficient absolute sum is $O(\log(D+2))$. At least one nonzero multiple of $4e_i$ therefore has bit coefficient $\Omega(1/(\sqrt k\log(k+2)))$.

Apply the sampled heavy-frequency decoder to the bounded bit. At any properly nonunit query $t$ return the gcd immediately. Substituting zero at the multiples of $N$ can alter a coefficient by at most $1/N$. For each recovered $f$, test $\gcd(N,M/\gcd(M,f))$. A nonzero local frequency has conductor a power of one prime, so this test gives a proper split even when $f$ itself is a multiple of $N$. The same argument applies to repeated factors. Computing either promised comparison from public input remains open. [Sampled Fourier decoder](quarter-fourier.md)

With logarithmic gap $1/64$, an assignment minimizing the total covariance inside the gap still yielded a split on all ten dense comparison runs. The strongest factor-revealing frequencies had magnitudes between $0.1227$ and $0.1913$. Independent CRT samples also checked total and local covariances on five- and twelve-prime controls. The fixtures synthesize comparison bits from known factors. [Reproduction](stationary_threshold.py)

### Evaluating a supplied frequency and retaining the upper digit

For the unmodified $L(t)=\log|F(t)|$, any supplied nonzero Fourier frequency $f$ admits an evaluation without a supplied factorization. Compute its conductor $d=M/\gcd(M,f)$. If $d$ is a prime power, exact power and primality tests give its base $p$ and successive divisions give the full component $q=p^{v_p(M)}$. Otherwise the coefficient is zero, since each local logarithm has frequencies in a single prime-power component.

For $q$ in the support, write $r\equiv f\cdot4^{-1}\pmod q$ and $s=\min(r,q-r)$ with canonical $1\le r<q$. Aliasing the log-cosine harmonic series gives
$$\widehat L(f)=\frac{(-1)^{s-1}}2\int_0^1\frac{x^{s-1}-x^{q-s-1}}{1+x^q}\,dx.$$
This is nonzero with the displayed sign because $q$ is odd and $s<q-s$. Substitute $u=x^q$ and expand $(1+u)^{-1}=\sum_{j\ge0}2^{-j-1}(1-u)^j$. The integrals of each power are rational beta integrals. Truncating after $J$ terms gives a one-sided absolute error bounded by $2^{-J-1}(1/s-1/(q-s))$. The bit cost is polynomial in $\log M$ and the requested precision using polynomial-time primality. The executable uses exact rational arithmetic and documents its primality backends. It checked 43,984 frequencies against full-grid transforms. [Dual evaluator](stationary_dual.py)

The nonzero support contains exactly $\sum_i(q_i-1)$ frequencies across the components. For a balanced semiprime and $M=N^2$, uniform probes require order $N$ samples to reach this support. Each hit itself gives a proper gcd via its conductor. The pointwise result leaves the bulk search over frequencies open.

There is a direct loss from taking $t$ only modulo $N$. If $P_i=\sqrt{q_i}=p_i^{v_{p_i}(N)}$, averaging $X_i(t)=\log|1+e_{q_i}(4a_it)|$ over the lifts of one residue modulo $N$ gives $P_i^{-1}\log|1+e_{P_i}(4a_it)|$, where $a_i=(M/q_i)^{-1}\pmod{q_i}$. This follows by multiplying the $P_i$ factors along that local lift orbit. The conditional centered log has $L^2$ norm $O(\sum_i1/P_i)$, and the same bound holds for its difference under doubling. Thus any bounded predictor depending only on $t\bmod N$ has covariance at most this size with the centered sum used in the comparison proof. For balanced semiprimes the bound goes to zero, while an admissible bit has covariance bounded below. The lift digit must be retained by a predictor for this target.

### Complete cubic and quartic sums

There is an exact polynomial-phase alternative to the inverse sum. If $\gcd(3t,N)=1$ and $M=N^2$, then
$$K_M(1,t^2)=\sum_{y\bmod M}e_M(t(3y-y^3)).$$
Writing $y=a+Nz$ cancels all blocks except $a^2=1\pmod N$. Each stationary $a$ has a unique lift $u^2=1\pmod M$ and polynomial phase $2tu$. This is the same stationary trace. The fixed comparison at normalized magnitude $1$ therefore also applies to this complete cubic sum. Small factors of $3$ can be detected before calling the evaluator. [Polynomial-phase diagnostic](stationary_cubic.py)

The quartic $y^4-2y^2$ gives a separate target for every odd $N$. For unit $t$,
$$G(t)=\frac1N\sum_{y\bmod M}e_M(t(y^4-2y^2))=\prod_i(1+2e_M(-e_i t)).$$
Its derivative is $4y(y-1)(y+1)$. At each prime power the three stationary lifts $0,1,-1$ give the phase values $0,-1,-1$. In particular $|G(t)|\ge1$, and
$$\log|G(t)|=k\log2+\Re\sum_i\sum_{h\ge1}\frac{(-1)^{h-1}}{h\,2^h}e_M(h e_i t).$$
The coefficient at $e_i$ has magnitude at least $0.24$. The leading term is $1/4$, and all aliases are at index at least $q_i-1\ge8$. After clamping a coarse magnitude estimate below at one, its logarithm is 1-Lipschitz. The same bounded Fourier decoder and conductor gcd give a split from sufficiently small constant additive error, with no clipping window or logarithmic singularity. The exact polynomial diagnostics checked 30 cubic and 45 quartic sums on odd fixtures, including repeated factors. Literal complete sums still scale with the modulus. [Cubic and quartic checks](stationary_cubic.py)

Quadratic completion identifies where the quartic loses cancellation. Write $g_M(s)=\sum_y e_M(sy^2)$. Completing the square in the Fourier transform of $e_M(tz^2)$ gives
$$G(t)=1+\frac{e_M(-t)}M\sum_{s\bmod M}e_M(-s^2/(4t)-s)\big(g_M(s)-N\big).$$
Here the denominator $4t$ is inverted modulo $M$. Unit $s$ give $g_M(s)=N$ because $M$ is an odd square. The terms $s=Nj$ contribute exactly $2^{\omega(N)}e_M(-t)$ by orthogonality on $y^2=1\pmod N$. Every remaining nonzero term has a proper $\gcd(s,N)$. On balanced two-prime inputs these indices have density $O(N^{-1/2})$. This rules out a direct uniform sampler over the remaining terms as a polynomial-bit way to access them. An aggregate that evaluates their contribution implicitly remains open. The diagnostic verified 30 decompositions against the literal quartic sums. [Gaussian completion checks](stationary_cubic.py)

### Precompute the stationary phases from one square-congruence scan

For the quartic, a critical residue $y$ has $y^2=s$, where $s$ is an idempotent. Over a local component, $s=0$ has one critical root and $s=1$ has two. The phase value is $-s$. Enumerate roots of $u^2=1\pmod N$ by the certified square-root-width lattice blocks, lift them to $N^2$, and set $s=(1+u)/2$. The multiplicity of $-s$ is the number of lower idempotents $a$ with $sa=a\pmod N$. This equals the number of subsets of the local components on which $s=1$. The cubic phases are the same lifted roots multiplied by two.

This produces a reference from $N$ with no supplied prime factors. Its preprocessing uses $O(\sqrt N\operatorname{poly}(\log N))$ bit work for the lattice blocks and $O(4^{\omega(N)}\operatorname{poly}(\log N))$ for incidence tests. The second term is $N^{o(1)}$ since the components contain distinct primes. Each query then uses $2^{\omega(N)}$ cached weighted phases. The tests checked roots and multiplicities on eight inputs, along with 24 quartic and 15 cubic sums by literal evaluation. At $N=11009$, the reference used 787 lattice blocks and 16 incidence tests in setup, followed by four weighted phases per query. The literal symmetric calculation uses 60,599,041 phases per query. The cache reuses the same work across scales, and the preprocessing still has exponential cost in $\log N$. [Cached reference](stationary_window_reference.py)

### Limits of lower-degree pieces and linear updates

Approximating the literal phase by a lower-degree polynomial on a long unit-step progression has a direct obstruction. More generally, on a progression of unit stride modulo $M$, the degree-$d$ leading coefficient is $b/M$ with $b$ a unit. Suppose an arbitrary real polynomial of degree below $d$ matches the phase modulo one to error $\varepsilon<2^{-d-1}$ on a consecutive index interval of length $L$. Write the phase difference as $k_x+r_x$ with $k_x\in\mathbb Z$ and $|r_x|\le\varepsilon$. Each $\Delta^d k_x$ must be the unique integer within $2^d\varepsilon$ of $d!b/M$. Thus $\Delta^d r_x$ is constant and has magnitude at least $1/M$ for $M>d!$. For a stride $h$ with $dh<L$, $\Delta_h^d r_x=h^d\Delta^d r_x$, yet $|\Delta_h^d r_x|\le2^d\varepsilon$. Consequently $L=O_d(1+(\varepsilon M)^{1/d})$. A polynomial number of such pieces cannot cover the full period. The argument concerns pointwise approximation modulo one.

Even the short nonlinear forward-difference update gives a long exact linear recurrence for the literal term stream. For squarefree $N=pq$ with $p,q\nmid d$, write $M=N^2$ and $f(y)=e_M(tP(y))$ for either degree-$d$ phase and unit scale $t$. In its length-$M$ transform, the coefficient at $k_0+Nj$ is
$$\widehat f(k_0+Nj)=\frac1N\sum_{a\bmod N:\,tP'(a)=k_0\bmod N}e_M(tP(a)-k_0a)e_N(-ja).$$
Each derivative fiber contains at most $R=(d-1)^2$ points by CRT. Hence every coefficient has magnitude at most $R/N$. By Parseval, at least $M/R^2$ coefficients are nonzero. Any approximation supported on $r$ frequencies of the same period has squared RMS error at least $1-rR^2/M$. An exact constant-coefficient recurrence for the period also needs order at least $M/R^2$, since its characteristic polynomial must vanish at every supported root of unity. These bounds apply even to the small-scale queries. The diagnostic checked 40 full-grid transforms against the fiber formula, with maximum discrepancy $1.25\times10^{-16}$. The smallest observed support fraction was $0.2746$. [Frequency diagnostic](polynomial_stream_limits.py)

### Two prime components need only scales up to $2N$

Assume $N$ has exactly two distinct odd prime divisors, allowing repeated powers, and write $M=N^2$. Small $N$ and the factor 3 can be removed by trial division. For the quartic, let $e$ be one primitive CRT idempotent modulo $M$. Reflect the angle of $v=2e-1\pmod{2M}$ to choose $0<v<M$. Then $v^2=1\pmod M$ and $v$ is mixed. For $c=\cos(\pi t/M)$ and $w=\cos(\pi vt/M)$, the magnitude of the normalized quartic is
$$|G(t)|^2=(5c+4w)^2+9\sin^2(\pi t/M).$$
Indeed, the two local phases multiply to $e_M(-t)$. Rotating the expanded product by $e^{\pi i t/M}$ gives real part $5c+4w$ and imaginary part $-3\sin(\pi t/M)$. At $t\le2N$ this real part is bounded away from zero for $N\ge 32$. A magnitude oracle with absolute error at most $10^{-7}$ therefore gives $w$ to error below $10^{-5}$ using the positive square root.

The cubic magnitude has the same readout with $v=4(2e-1)\pmod{2M}$ reflected to $0<v<M$. Now $v^2=16\pmod M$ and the signed normalized trace is $2\cos(4\pi t/M)+2\cos(\pi vt/M)$. The second cosine is approximated by half the magnitude minus $\cos(4\pi t/M)$. The possible negative sign costs at most $2(1-\cos(4\pi t/M))\le 64\pi^2/N^2$ on the same scales. Thus the same accuracy bound holds for $N\ge 2^{14}$ after a constant-size trial-division precheck.

For either readout, start with $t=1$. If the first cosine is near $-1$, reflect $v$ to $u=M-v$ and multiply each readout by $(-1)^t$. Otherwise take $u=v$. If the resulting first cosine is above $0.9$, double the scale until the estimated cosine crosses $0.9$. This produces an anchor $s$ with $\theta=\pi su/M$ having sine bounded below by $0.4$. The first crossing keeps the positive angle below $1$ in the doubling case. Any mixed $u$ satisfies $\min(u,M-u)\ge N$: for a smaller representative its square minus $1$ or $16$ could vanish modulo $M$ only by integer equality with the public root. In particular $s\le N/2$ after the precheck.

At scale $s2^j$ query also $s(2^j+1)$ or $s(2^j-1)$. A proper gcd of any query scale with $N$ already suffices. The two shifted scales cannot both be multiples of odd $N$. The cosine addition law gives the sine of $2^j\theta$ to constant error using the anchor, so the circle angle is determined to error below $\rho=10^{-3}$. Dividing by $2^j$ and choosing the lift closest to the preceding estimate is unambiguous since $3\rho<\pi$. The error in $\theta$ after this step is at most $\rho/2^j$. Stop at the first $s2^j\ge N/2$. The largest queried scale is below $2N$, and the inferred $u$ has error at most $2\rho N/\pi<N/64$. The certified quadratic lattice for modulus $M$ recovers a root from this short interval, and the gcd of $u-1$ or $u-4$ with $N$ verifies the split. All public calculations and the $O(\log N)$ oracle calls are deterministic. [Quadratic lattice](lattice-window.md)

The diagnostic checked the phase intervals on 54 synthetic controls with bounded noise, including endpoint stress phases and repeated prime powers. The largest queried scale was $1.179N$, and the largest coordinate error was $8.18\times10^{-8}N$. It exercises the numerical reconstruction separately from the lattice finish. Evaluating the polynomial sums at these scales in polynomial bit time remains open. [Phase interval checks](small_scale_phase_check.py)

## One quadratic box count with no clipping

There is also a complete count target using idempotents, with no arcs or windows. Count $0\le s,y<N$ satisfying $s(s-1)=sy=0\pmod N$. In a component $q_i=p_i^{e_i}$, the selector $s=0$ allows $q_i$ choices for $y$, while $s=1$ forces $y=0$. The count is $\prod_i(q_i+1)$. For two components it yields $q_1+q_2$ by subtracting $N+1$, and a quadratic equation recovers both. Two bounded quotient coordinates let one pack the congruences into one equation with quadratic part of rank two. Additive error below $1/2$ is sufficient by rounding.

The same construction gives one count for general $N$ when the number of coordinates may grow. Add $r$ pairs $(z_j,w_j)$ with $w_j=s z_j$ and $z_j(w_j-1)=0\pmod N$. On $s=0$ the pairs vanish; on $s=1$ they give $A=2^r$ choices in place of one. The count becomes $P(A)=\prod_i(A+q_i)$. Choose $r=2\operatorname{bit\_length}(N)$, so $A>2^{\omega(N)}N$ exceeds every coefficient of $P$. Its base-$A$ digits give the exact polynomial, and integer polynomial roots give the components. For packing, bind each polynomial residue to a unique integer quotient. A base greater than twice the largest possible residual makes a single weighted sum of the residuals vanish only when they all vanish. The box, coefficients and count have polynomial bit length. This gives a deterministic one-query reduction to an ordinary count with one quadratic equation. A polynomial-bit evaluator for the count is open. [Count construction and checks](idempotent_count.py)

### Absolute error, relative error, and small residues

For two components, a power query preserves the four-coordinate count and permits much larger additive error. Write $N=ab$, $S=a+b$. At modulus $L=N^m$, subtract $L+1$ from the count to get $D_m(S)=a^m+b^m$. This has the public recurrence $D_0=2$, $D_1=S$, $D_j=SD_{j-1}-ND_{j-2}$. On real $S\ge2\sqrt N$ its derivative is
$$D_m'(S)=m\sum_{i=0}^{m-1}a^i b^{m-1-i}\ge m^2 N^{(m-1)/2}.$$
Pair terms in reverse order and apply AM–GM. The endpoint follows by continuity. Thus absolute error less than $(m^2/2)N^{(m-1)/2}$ allows monotone binary search for the unique nearest integer $S$ and exact quadratic reconstruction. Any fixed promise $L^\alpha$ with $\alpha<1/2$ is enough by taking a fixed $m>1/(1-2\alpha)$. This applies to equal-size, imbalanced, and repeated-prime components. The same excess power sum can be counted on modulus $N$ by excluding public selectors $s=0,1$ and using $m$ independent coordinates $y_i$ with $sy_i=0\pmod N$. The packed quadratic part has rank two because all quadratic monomials have a factor $s$.

When the count evaluator allows additional components, known padding permits any fixed sublinear absolute error $L^\alpha$, $\alpha<1$. For odd $N$ use $L=NP$ with $P=2^b$ public. For any previously chosen $A$, the new count is $(P+A)P_N(A)$, where $P_N(A)=\prod_i(q_i+A)$. Choose $b$ so $\alpha\operatorname{bit\_length}(N)-(1-\alpha)b<-1$. Dividing the noisy result by $P+A$ gives error below $1/2$, so rounding recovers the exact count. The padding keeps the query bit length polynomial and allows the existing deterministic radix decoder for general $N$.

Relative error behaves differently for both transforms. Padding preserves relative error. For the pair power count, write $S=2\sqrt N\cosh\gamma$ and $D_m=2N^{m/2}\cosh(m\gamma)$. Then $D_m'/D_m\le m^2/S$ by concavity of $\tanh$. Adjacent candidate sums thus have relative spacing at most $O(m^2/\sqrt N)$ for polynomial $m$. In fact ordinary relative approximation to $P_N(1)$ is easy. Trial-divide and strip every component with underlying prime at most $B=\lceil2\operatorname{bit\_length}(N)/\varepsilon\rceil$. For unresolved cofactor $R$, use $R$ in place of $P_R(1)$. The missing factor is $\prod_{q\mid\mid R}(1+1/q)\le\exp(\operatorname{bit\_length}(N)/(B+1))\le1+\varepsilon$ for $0<\varepsilon\le1$. This gives a certified interval in polynomial time in $\log N$ and $1/\varepsilon$. The diagnostic passed 42 power-query checks, 36 padded queries, and 27 relative intervals. [Precision checks](count_precision.py)

At the square-root absolute-error boundary for power queries, a fixed component ratio $b/a\ge1+\delta$ permits $m=O_\delta(\log N)$. The derivative is at least $mb^{m-1}$, so the spacing dominates $N^{m/2}$ for a sufficiently large constant in $m$. The same lower bound applies to the lower adjacent step with a smaller constant imbalance for large $N$. In the near-balanced regime the public surrogate $L+1+2\sqrt L$ can instead meet the entire error budget. If $|\gamma|\le c_0/m_{\max}$, its error is at most $2\sqrt L(\cosh c_0-1)$ at every exponent up to $m_{\max}$. Thus such outcomes can be reproduced using only $N$ in that regime. The numerical checks include two imbalanced decodes and five near-balanced surrogate controls. [Boundary checks](count_precision.py)

Small modular answers also suffice for deterministic decoding. With $K=\lfloor\log_2N\rfloor$, choose auxiliary primes $\ell$ where $2^0,\ldots,2^{K-1}$ are distinct. Excluding prime divisors of $\prod_{j=1}^{K-1}(2^j-1)$ discards at most $O(K^2)$ primes by bit length, so polynomially many small candidates give enough retained primes. At the first retained prime, interpolate $(P_N(X)-N)/X$ from $K$ count residues at $X=2^r$ and learn the degree $k$ by monicity. At each later prime, use $k-1$ points for $(P_N(X)-N-X^k)/X$. CRT with a product exceeding $2^K N$ identifies every coefficient exactly. The eight-component fixture used 84 oracle calls, with largest auxiliary prime 67. The diagnostic uses synthetic counts and independent selector scans as controls. [Residue decoder](idempotent_residues.py)

### One-bit answers and smaller boxes

Arbitrary positive $A$ is available in the same selector gadget. Use $r=\lceil\log_2 A\rceil$ binary coordinates on $s=1$. If $A=2^r$, all strings qualify. Otherwise append Boolean states for the predicate that the processed lower bits encode an integer below the corresponding prefix of $A$. Starting at zero, one step is $b'=(1-z)b$ at a zero bit of $A$ and $b'=1-z+zb$ at a one bit. These are quadratic equations. Fix the final state to one. At $s=0$ all bits are zero and automatically meet every positive threshold. At $s=1$ exactly $A$ strings qualify. Each state is unique, and bounded quotients pack the system into one quadratic equality. This gives $P_N(A)=\prod_i(q_i+A)$ with at most $6r+4$ coordinates. [Bounded selector construction](idempotent_zero_bits.py)

For a small prime $\ell$, ask only whether $P_N(A)$ is zero modulo $\ell$, scanning $A=1,\ldots,\ell$. This gives the set of distinct component residues. If $\ell$ does not divide $\prod_{i<j}(q_i-q_j)$, the set has $k=\omega(N)$ elements and determines the monic polynomial modulo $\ell$. For $n=\operatorname{bit\_length}(N)$ the difference product excludes fewer than $n^3$ primes. Scan the first $n^3+2n+1$ primes, retain those with the largest observed set size, and combine their coefficients by CRT. Their product exceeds $2^nN$, a bound on each coefficient. The maximum set size gives the degree without a supplied factor count. Every query uses one bit and $O(\log n)$ coordinates because the auxiliary primes are polynomial in $n$. The reference decoder can stop earlier on a verified prime-power decomposition. Six synthetic decodes and 30 explicit selector counts passed. The eight-component control used 568 bits with largest auxiliary prime 67. [Zero-bit diagnostic](idempotent_zero_bits.py)

For two odd components $N=PQ$, one fixed half-selector interval yields a deterministic parity-only decoder with four coordinates. The two mixed selectors sum to $N+1$, and exactly one lies in $[2,(N-1)/2]$. Its count with $0\le y\le B$ is $1+\lfloor B/d\rfloor$ for one component $d$. Query at $B=2^j$ and subtract the public one modulo two. Each parity is the next binary digit of $1/d$. At the largest $K=2^j\le N-1$, recover $h=\lfloor K/d\rfloor$. The other component $N/d$ belongs to $[Nh/K,N(h+1)/K)$, of width at most two, so direct divisor checks finish. In the full interval $[2,N-1]$ the count is instead $2+h_j$ with $h_j=\lfloor2^j/P\rfloor+\lfloor2^j/Q\rfloor$. A residue modulo three gives the next carry-free digit sum $h_j-2h_{j-1}\in\{0,1,2\}$. This determines $P+Q$ to an interval of width at most four at the same maximum bound. Both deterministic decoders use $O(\log N)$ queries. [Selector digit checks](selector_digits.py)

The full interval also supports parity alone with a sampled Fourier decoder. Its sign as a function of uniform $B\bmod N$ is $(-1)^{\lfloor B/P\rfloor+\lfloor B/Q\rfloor}=(-1)^{(B\bmod P)+(B\bmod Q)}$. Over odd modulus $d$, the local parity wave has transform magnitude $1/(d|\cos(\pi h/d)|)$, at least $2/\pi$ at $h=(d\pm1)/2$. CRT gives heavy coefficients of size at least $(2/\pi)^2$ at frequencies $(\pm P\pm Q)/2$. Recover candidates with the sampled decoder and test their doubled centered magnitudes as either a sum or a difference. The parity at the public scales $B=\lfloor N/2^j\rfloor$ also gives the exact bits of $P\mathbin{\rm XOR}Q$ by integer division. The diagnostic checked ten bounded-digit cases, including repeated prime powers, and five unrestricted parity spectra. [Spectral checks](selector_digits.py) · [Sampled decoder](quarter-fourier.md)

The complete count has much coarser native residues at fixed bases. Modulo four, strip the known power of two; the odd part contributes zero if it has at least two distinct primes and otherwise its value follows by prime-power testing. For odd $3\nmid N$, the complete count is nonzero modulo three exactly when all components satisfy $q_i\equiv1\pmod3$. Equivalently, every prime $p\equiv2\pmod3$ has even exponent, the norm criterion for $x^2-xy+y^2$. On a squarefree input the zero bit is the fixed-discriminant residuosity obstruction for $-3$. These statements concern the unshifted complete count. The varying-bound parity construction still needs its own evaluator.

### Native zero-bit evaluation at large auxiliary primes

For one supplied $A$ and auxiliary prime $\ell$, the bit $P_N(A)\equiv0\pmod\ell$ asks whether a complete prime-power component belongs to $r=-A\bmod\ell$. Strip any public $\ell$-power first. If that component does not already make the bit zero, continue on the coprime residual. There $r=0$ gives no hit. A component at most $\sqrt N$ can be found in the progression $d\equiv r\pmod\ell$. A larger component has a unitary complement at most $\sqrt N$ in $d\equiv N/r\pmod\ell$. Test $d=1$ directly. The verified candidate on the appropriate side must itself be a prime power, and $\gcd(d,N/d)=1$ ensures a complete component. [Native large-prime bit](large_mod_residue_evaluator.py)

For a progression in the divisor band $[2^j,2^{j+1})$, use $n=\operatorname{bit\_length}(N)$ and block coordinate $0\le x\le X=\lfloor 2^{j^2/n}/16\rfloor$. A divisor in this progression has the form $a+\ell x$, hence $f(x)=x+a\ell^{-1}\pmod N$ vanishes modulo that divisor. Use the $n$ rows $N^{j-i}f^i$, $0\le i<j$, and $x^i f^j$, $0\le i<n-j$, after substitution $x\mapsto Xx$. Each row is divisible by $d^j$ at a true root. The determinant is $N^{j(j+1)/2}X^{n(n-1)/2}$. Dividing the LLL evaluation bound by $(2^j)^j$ gives at most
$$\sqrt n\,2^{(n-1)/4+j/2-j^2/(2n)}16^{-(n-1)/2}<1.$$
Thus all true roots are ordinary integer roots of the reduced polynomial. Shorter blocks are checked directly. The integer exponent floor used by the executable is still within a constant factor of the stated width. Checking all roots, including the primality checks on the appropriate side, costs polynomial bit time per block.

There are $O(1+2^{j-j^2/n}/\ell)$ blocks in a band. Since $j-j^2/n\le n/4$ up to the square-root cutoff, the full cost per bit is $\widetilde O(1+N^{1/4}/\ell)$, with polynomial bit overhead and no supplied factors. This is polynomial bit time for a *specified* bit at $\ell\ge N^{1/4}$. It applies to repeated prime powers and to arbitrary numbers of components. The diagnostic verified 451 synthetic bits, including true large components found through their small complements and false composite-complement hits. [Lattice certificate and controls](large_mod_residue_evaluator.py)

On squarefree semiprimes a separate Pollard–Strassen progression evaluator costs $\widetilde O(1+N^{1/4}/\sqrt\ell)$. Scaling a progression by $\ell^{-1}$ modulo $N$ makes it contiguous for the existing product and remainder tree. Nonunit hits yield the smaller prime, whose residue verifies the answer. A progression can also be certified empty of nonunits without extracting a component. The code checked 399 bits, including 239 negative decisions without factor recovery. [Progression reference](sparse_residue_evaluator.py)

The asymptotic tradeoff is in the total query count. The earlier zero-bit decoder scans all $\ell$ possible values of $A$ at each retained auxiliary prime. With the lattice evaluator this costs $\widetilde O(\ell+N^{1/4})$ per prime, even when one bit is cheap. On two-component inputs and $\ell\nmid N$, the unstructured equality-query model has about $\ell/2$ possible unordered residue pairs $\{u,N/u\}$. Each point query tests just one pair. A random search for any nonzero-support position takes order $\ell$ queries in that model. A factorization algorithm must exploit more arithmetic than this scan, or evaluate at small primes without the $N^{1/4}/\ell$ block cost.

For two components, a dense bit at $\ell\ge N^{1/4}$ gives a separate route to bulk extraction. An inverse-polynomial advantage in predicting the centered quarter sign of $P_N(A)\bmod\ell$ suffices for sampled Fourier recovery of the component sum modulo $\ell$, followed by the native lattice. On a balanced semiprime distribution, predictors based only on $N\bmod\ell$ have exponentially small average advantage. Even an arbitrary short summary of the full input before seeing $A$ needs about $\frac14\log_2N$ bits to support inverse-polynomial advantage. [Prediction reduction and congruence bound](dense-count-prediction.md)

Adding independently sampled prime moduli gives negligible prediction advantage even when their combined CRT modulus with $\ell$ is $N^{1-\eta}$ for fixed $\eta>0$ and the target shift is fixed independently of the extra moduli. The same comparison covers a fixed vector of shifts and successive independent residues. [Several public congruences](congruence-summary.md)

### Shifted power-of-two bits and a binary search for a component

Keep the odd input $N$ fixed and let a query ask whether $2^b$ divides $P_N(A)$ at a positive shift $A$. For two complete components $N=PQ$ and an odd $A$, write $u=v_2(P+A)$, $v=v_2(Q+A)$, and $c=v_2(N-A^2)$, with $c=\infty$ when $N=A^2$. The identity
$$N-A^2=(P+A)(Q+A)-A((P+A)+(Q+A))$$
gives $c=\min(u,v)$ when $u\ne v$ and $c\ge u$ when $u=v$. For $m=\max(u,v)$, the count valuation is therefore $m+\min(m,c)$. The query is equivalent to a component in $-A\bmod 2^h$ at the public depth
$$h=\max(\lceil b/2\rceil,b-c).$$
For $c=\infty$, use $h=\lceil b/2\rceil$. An even $A$ gives an odd count. The progression lattice above uses only that the step is coprime to $N$, so it evaluates this bit from $N,A,b$ in $(1+N^{1/4}/2^h)\operatorname{poly}(\log N+\log(A+1)+b)$ bit operations. In particular, $b\ge 2\lceil n/4\rceil$ always suffices for polynomial bit time, where $n=\operatorname{bit\_length}(N)$. The test also applies at smaller $b$ when $b-c\ge\lceil n/4\rceil$.

In the other direction, to test a class $r\bmod 2^h$, take $A=-r\bmod 2^h$ and query at $b=h+\min(h,c)$. Starting from the occupied odd class, one query per level chooses an occupied child. After $\lceil n/4\rceil-1$ queries, the residue has enough bits for the native lattice to return a verified component. The box uses $O(n)$ coordinates via the arbitrary-shift construction above. The decoder never visits all classes at its terminal depth. Native execution still pays a power of $N$ on the shallow levels. For example, on squarefree two-component inputs with $N\equiv1\pmod4$, the level-two class $3\bmod4$ is occupied exactly when $-1$ fails to be a square modulo $N$.

For any number of odd components, use an upper bound $K$ on their number, such as $n$. Test the class $r\bmod 2^h$ by taking one shift from each lift of $-r$ modulo $2^{h+s}$, where $2^s>K$ and $s$ is minimal. If the class is empty all shifts have the same count valuation. If it is occupied, there are both occupied and empty leaves among the lifts. Climb from an empty leaf to the first occupied ancestor. Its two children give a pair of shifts whose valuations differ. All components outside the ancestor give equal contributions, and all components inside it contribute an extra bit of valuation only on the occupied side. The lower valuation is below $K(h+s)$, so capping at that value still detects variation. Binary search for one capped valuation and compare each remaining lift at that threshold and the next one. A class test uses $O(K+\log(K(h+s)))$ zero bits. The binary search uses $O(n^2)$ bits per split with $K=n$, then uses the same native lattice. Recurse on verified divisors for complete factorization. Every shift and answer modulus has polynomial bit length. This gives a single fixed answer prime for the oracle reduction. Native evaluation of the shallow queries for general inputs remains open. [Power-of-two evaluator and checks](prime_power_count_bits.py)

### The four-coordinate count with general odd inputs

The unamplified count $E=\prod_i(p_i^{e_i}+1)$ itself suffices for a randomized split on any odd nonsquare input with at least two distinct primes. Choose a component $p^e$ with odd $e$, so $p+1\mid E$. In the quadratic ring modulo $N$, sample public $D,a,b$ and form $x=(a+b\sqrt D)/(a-b\sqrt D)$ when its denominator has invertible norm. A proper gcd of the norm already splits $N$. On the event that $D$ is a nonsquare modulo $p$ and $(a,b)$ is nonzero there, the reduction of $x$ is uniform in the cyclic group of order $p+1$. CRT makes this component independent of any other prime component. Write $E=2^j E_0$ with $E_0$ odd. In the chain $x^{E_0},x^{2E_0},\ldots,x^E$, the first identity time modulo $p$ has each atom of probability at most $1/2$. It therefore differs from the identity time modulo a second prime with probability at least $1/2$, including the case where the second component never reaches the identity. A gcd of the two coefficients of a chain value minus one with $N$ splits at that point. Any nonunit norm at other primes still gives an early gcd when the norm is a unit at $p$. The event at $p$ has absolute constant probability. Exact square-root preprocessing reduces the all-even exponent case to this one, and primality and perfect-power tests handle leaves. This uses the same rank-two count and a randomized group calculation, with one count per split.

## Native unweighted counts and joint phase moments

The number of stationary residues can be evaluated from $N$ without listing the roots. First remove any maximal perfect power, which preserves the distinct prime factors. For a composite base $B$, strip all prime powers with prime at most $\lfloor B^{1/3}\rfloor$ using the repository's bounded Pollard–Strassen product and remainder trees. The remaining cofactor has at most two prime factors counted with multiplicity. Primality and an exact square test distinguish an empty cofactor, a prime, a prime square, and a product of two distinct primes. In the last case the cofactor can stay intact. This gives $2^{\omega(N)}$ idempotents, $2^{\omega(N)}$ cubic critical roots when $\gcd(N,6)=1$, and $3^{\omega(N)}$ quartic critical roots when $N$ is odd. [Product and remainder trees](https://doi.org/10.1137/S0097539704443793)

The bounded search costs $\widetilde O(B^{1/6})$ bit operations, including location of the small prime factors by gcd. The reference checked direct enumeration for 512 moduli and six larger controls covering prime powers and unsplit cofactors. At the 70-bit input $N=1050809297549059047257$ it left the input intact and certified four idempotents and nine quartic critical roots with 3,189 block gcds. The code uses proved primality in its classification. It computes counts of stationary points, so it leaves their separate phase weights unresolved. [Unweighted evaluator](stationary_count.py)

These counts suffice for a broad class of exact joint moments. For odd $N$, and with $3\nmid N$ when using the cubic, take uniform unit $t\bmod N^2$. Form a joint moment of normalized cubic values $F(m_jt)$ and squared quartic magnitudes $|G(m_jt)|^2$, with each multiplier a unit and fixed nonnegative integral exponents $r_j$. Each prime component $q_i=p_i^{e_i}$ contributes the same Laurent polynomial $H(z)$ evaluated at a local unit phase with denominator $q_i^2$. A cubic factor is $z^{m_j}+z^{-m_j}$, and a squared quartic factor is $5+2(z^{m_j}+z^{-m_j})$. The absolute degree of the joint polynomial is at most $D=\sum_jm_jr_j$. If $D<\min_i q_i^2/p_i$, the only retained local term is the constant coefficient. The average over units of $e_{q_i^2}(h\,t)$ is zero at nonzero $|h|<q_i^2/p_i$. CRT independence then gives the exact joint moment $([z^0]H)^{\omega(N)}$. In particular these moments carry the unweighted component count and no phase location data. The diagnostic matched 25 joint moments and two cases at the first alias boundary. [Moment controls](phase_moment_control.py)

Run the native count with the dependencies used by the existing polynomial product code.

```sh
uv run --no-project --with sympy --with python-flint==0.9.0 --with gmpy2 python experiments/polylog_factoring_2026_11_27/stationary_count.py
```

## Factor-supplied range control and hardness of arbitrary windows

The retained reciprocal spectrum can be evaluated with $O((K+1)2^{\lceil\omega(N)/2\rceil}\operatorname{poly}(\log N))$ work per digit at fixed accuracy and a fixed number of denominator intervals, given the prime powers of $N$. For a retained slope $b$, square roots of $(1-b)^{-1}$ modulo the prime-power components of $N^2$ give CRT sign choices. Lift a candidate lower digit to $r=a+Nh$ with $(1-b)r^2=c^2\pmod{N^2}$. Then the phase at $a$ is $(2-2b)r+ba\pmod{N^2}$ by subtracting the lift change $Nbh$ from the phase at $r$. Its exponential factors across two half lists, with a single wrap correction $e_N(-b)$ when the lower digits sum to at least $N$. Sort the right half list by lower digit and take prefix sums of phase weights. Each left choice queries shifted right intervals where the geometric lift weight is constant. The ordering is reused between digits. Square roots and lifting are included in the setup. The input factorization is supplied. [CRT evaluator](crt_range.py)

The implementation passed 352 local-root checks and 420 comparisons against the retained lower-digit scan, including repeated factors. On $N=35336848261$ with eight distinct primes, a ten-million-digit window and $K=32$ gave five retained slope classes. The reference used 81 phase evaluations and 160 range searches per tested digit after setup. The fixture window was placed around a known mixed root. Run `python crt_range.py 11 13 17 19 23 29 31 37 --start 9632322254 --width 10000000 --cutoff 32 --digit 0 --digit 17` to reproduce it. [Reproduction and counters](crt_range.py)

Exact clipped root counting is #P-hard on arbitrary windows, even given the factorization and a unit whose square is the target. For positive subset weights $w_i$ and target $T_0$, write $T=2T_0-\sum_i w_i$ and choose $L=16(1+\sum_i w_i+|T|)$. Choose powers $q_i$ of distinct small odd primes, all larger than $2^{m+8}mL$ for $m$ weights, and take $N=\prod_i q_i$. Choose a unit $k_i\bmod q_i$ with $|k_i/q_i-w_i/L|\le2/q_i$ by rounding and adjusting one unit. The CRT sign choices for the known square with components $(N/q_i)k_i$ all lie at circle positions $\sum_i\sigma_i k_i/q_i\bmod1$. A cyclic window of radius $1/(4L)$ centered at $T/L$ selects exactly the target subset sums. Every parameter has polynomial bit length.

The same construction gives hardness of constant-additive-error evaluation of the real clipped stationary sum. Choose $k'_i\in[1,q_i)$ with $(N/q_i)k'_i\equiv k_i\pmod{q_i}$ and set $V_i=(N/q_i)^2k'_i$. The roots of $(\sum_i V_i)^2$ modulo $N^2$ are the signed sums of $V_i$. Their lower digits are unchanged and each phase $e_{N^2}(2r)$ is within $4\pi\sum_i1/q_i$ of one. The sum of all phase errors is below $1/8$. Approximating the clipped real sum to $1/4$ and rounding recovers the exact subset count. Two shifted half-width queries with error at most $1/8$ also suffice. Their difference removes a copy of the target window shifted by $(N-1)/2$, where there are no roots. The reduction uses adversarial windows with an unbounded number of distinct primes. It leaves the random isolation promise and the unmasked magnitude target open. The diagnostic checked 49 encodings, with moduli up to 375 bits. [Encoding diagnostic](stationary_hardness.py)

## Acceptance test for an evaluator

Use the unfactored input and public window parameters. Compare the exact residue with a direct row scan on both sides of a transition. For the first check, use the two semiprime controls 11,009 and 38,942,974,393, then add repeated-factor inputs such as 315 and 1,575. Include queries with no mixed roots, queries containing multiple mixed roots, and shifts for which the public-root or axis correction changes the raw count. Charge preprocessing, empty blocks, endpoint corrections and any auxiliary modulus construction. After the finite check, give a bound in the bit length for the entire split, including every query the decoder needs.

Full-period totals, local CRT counts taken independently, and representations supplied after finding the hidden root are correctness controls. A successful evaluator must account for which two local residues occur in the same clipped integer interval. On the class formulation, require counts only at the powers actually queried by the reduction. A full-orbit evaluator solves a stronger task.

## Restricted approaches already checked

| Approach | Established restriction |
|---|---|
| Explicit separation of the cutoff into functions of the two prime residues | The unfiltered row can have rank $\Omega(\sqrt N)$. The mixed filtered table can still have rank $\Theta(N^{1/8})$, even when one direction suffices for a closed-form sum. [Full boundary](fixed-cutoff-crt-rank.md) · [Filtered table](filtered-crt-rank.md) |
| Stationary linear state updates | The shift-indexed sequence requires $\Omega(\sqrt N)$ dimension on balanced semiprimes. The full odd-class orbit needs order greater than $L/4$. Read-once binary matrix products can also have exponential width on general inputs. [Shift](window-threshold.md) · [Class power](class-exponent-period.md) · [Binary width](binary-prefix-rank.md) |
| Uniform-input modular samplers | Low-degree rational maps have small success under the square decoder. On independent CRT outputs a pairwise gcd captures rare inverse-polynomial success. Equality branches can be instrumented with gcd probes. These arguments leave integer-representative operations open. [Rational maps](uniform-rational-sampling.md) · [Power maps](power-sampling.md) · [Independent outputs](independent-sampling.md) · [Equality branches](arithmetic-branching.md) |
| Universal shift certificates for mixed roots | Removing the public roots leaves the low-degree ideal of vanishing certificates unchanged. The argument is for every integer lift and leaves interval-specific certificates open. [Proof](mixed-root-certificates.md) |
| Fixed finite families of unweighted cyclic binomial folds | Infinitely many balanced semiprimes make all individual folds units although the exact middle coefficient splits. The proof uses bounded gaps in a fixed progression and does not address growing width families or combined outputs. [Proof](fixed-cyclic-folds.md) |
| Exact arbitrary affine root windows | Counting the selected roots is #P-hard and parity is $\oplus$P-hard even with the modulus factorization supplied. The reduction does not cover unscaled or doubling-only windows. [Proof](affine-root-hardness.md) |
| Genus characters and fixed character quotients on the cyclic class family | Genus characters are constant on every odd power. Finite quotient collisions occur before the queried cutoff on three controls. The collision experiment is not an asymptotic lower bound. [Audit](cyclic-class-evaluator-audit.md) |
| Literal floor-sum reciprocity for the fixed-cap moment | Swapping the summations retains a square boundary and the longer axis. The direct exact sum has $\Theta(N^{1/2}\Delta^{1/4})$ terms on the generic branch. [Identity and checker](fixed-cap-carries.md) |

## Complex phase of a cyclotomic polynomial

For distinct primes $p,q$ and $N=pq$, take $z=\exp(i\pi/N)$. The identity
$\Phi_N(z)=(1-z^N)(1-z)/((1-z^p)(1-z^q))$ gives principal argument
$\pi(N+1-p-q)/(2N)$: each factor $1-e^{it}$ has argument $t/2-\pi/2$ for $0<t\le\pi$.
Thus rounding $2N\arg(\Phi_N(z))/\pi$ recovers the totient, then the factor sum.
The modulus is at least $4/\pi^2$ by $2x/\pi\le\sin x\le x$ on $[0,\pi/2]$.
Absolute error $1/(10N)$ suffices, so precision costs only $O(\log N)$ bits.
This is an evaluator equivalence for semiprimes. With factors the four powers are cheap.
From $N$ alone, the formula for $z^N-1$ includes roots of every order dividing
$N$; extracting the primitive-root contribution in polynomial bit time is the open step here.

### Constant absolute precision via conjugate samples

For each auxiliary prime $r\ge17$ coprime to $N=pq$ (distinct primes), put
$z_k=\exp(2\pi i k/r)$. Use indices for which both $k$ and $Nk$ modulo $r$
lie in $[r/8,7r/8]$. The four-chord formula bounds
$|\Phi_N(z_k)|\ge\sin^2(\pi/8)>0.14$ there. Reciprocity gives
$\Phi_N(z_k)/\overline{\Phi_N(z_k)}=z_k^{\varphi(N)}$.
Given complex values within 0.01 in absolute distance, their ratios to their
conjugates err by at most $0.02/(0.14-0.01)<0.16$.
Enumerate the residues $a$ modulo $r$ and retain those whose predicted ratios
$z_k^a$ lie within 0.2 of every observed ratio. For any wrong $a$, multiplication
by $a-\varphi(N)$ permutes residues. There is a $k$ for which all three of
$k,Nk,(a-\varphi(N))k$ are in the indicated interval modulo $r$: each
condition excludes at most $r/4+1$ indices and $3(r/4+1)<r$.
At this index the two predicted ratios differ by at least $2\sin(\pi/8)>0.76$.
Hence the surviving residue is unique. CRT over primes with product exceeding
$N$ recovers the totient. The prime number theorem allows $r=O(\log N)$
asymptotically, and an auxiliary prime dividing $N$ already splits it.
This reduces the numerical specification of a sufficient evaluator to constant
absolute accuracy on small-order roots. It still requires a way to evaluate the
primitive contribution from $N$ alone. In particular $N$ modulo one probe
order cannot generally give the local answer: $33$ and $305$ are both $16$
modulo $17$, but their totients are $20$ and $240$, distinct modulo $17$.

### Moving the probe inside the disk

Write $N=pq$ with odd primes $p<q$, and put $a=R^p$ for $0<R<1$.
Throughout $|z|\le R$ the four-chord identity gives
$|\Phi_N(z)-(1-z)|\le 2(2a+2a^2)/(1-a)^2$ by expanding the numerator
of the difference. At $R=\exp(-7/p)$ this is below 0.004. Thus the same
linear polynomial already meets the 0.01 tolerance throughout that disk.
At $R=\exp(-1/p)$, however, $z=-R$ gives
$(1+R)-\Phi_N(-R)=(1+R)(a+R^q+aR^q-R^N)/((1+a)(1+R^q))$,
at least $(e^{-1}-e^{-q})/4>0.08$.
The transition for a fixed absolute signal therefore occurs at radial distance
of order $1/p$ from the unit circle. At the origin the first coefficient where
$\Phi_N$ differs from $1-z$ is the coefficient of $z^p$, equal to 1.
This excludes extracting the first deviation by reading a polynomial-in-bit-length
Taylor prefix for balanced semiprimes. The argument gives no lower bound on
evaluation by a different representation.

### Magnitude-only samples with 1% relative error

For $N=pq$ with distinct primes, let $r>5$ be a prime coprime to $N$.
Use every nontrivial $r$th root $z$ and a 1%-relative estimate of
$|\Phi_N(z)|$. Divide $|(1-z^N)(1-z)|^2$ by the squared estimate.
The exact quotient is $D(z)$ for the Laurent polynomial
$D(X)=(2-X^p-X^{-p})(2-X^q-X^{-q})$. Since $0\le D(z)\le16$,
the absolute error is at most $16(0.99^{-2}-1)<0.33$. Supply $D(1)=0$.
The normalized inverse discrete Fourier transform now gives every integer
coefficient $c_j$ of $D$ modulo $X^r-1$ within 0.33, so rounding is exact.

The sixth moment obeys
$\sum_{j=0}^{r-1} j^6 c_j=60N^2(p^2+q^2)\pmod r$.
Indeed exponents may be reduced modulo $r$ before taking their sixth powers.
Before reduction, the moment is the sixth derivative of $D(e^t)$ at zero:
each factor begins $-p^2t^2-p^4t^4/12$ or its counterpart for $q$.
Divide modulo $r$ by $60N^2$. CRT with product exceeding $N^2$ gives
$p^2+q^2$ as an integer and adding $2N$ gives $(p+q)^2$.
The prime sizes and transform lengths are polynomial in the input bit length.
At these probes $|\Phi_N(z)|\ge4/r^2$ by the chord bound, so ordinary
polynomial-bit arithmetic suffices for the decoder. The outstanding evaluation
problem is to obtain those real magnitudes from $N$ alone.

### Uniform sampling of the nonprimitive-root correction

The product over all nonidentity $N$th roots has public magnitude
$B=|(z^N-1)/(z-1)|$. To obtain $\log|\Phi_N(z)|$, subtract from $\log B$
the sum of $\log|z-e^{2\pi i j/N}|$ over $1\le j<N$ with $\gcd(j,N)>1$.
For distinct primes $N=pq$, a uniform index hits this correction with exact
probability $h=(p+q-2)/(N-1)$. Independent uniform sampling of the weighted
indicator gives zero correction on the event of no hit, of probability $(1-h)^m$
after $m$ draws. The first hit itself factors $N$.

This causes actual magnitude error on an infinite family. At $z=e^{2\pi i/5}$
take distinct primes $p,q\equiv2\pmod5$. Then $B=1$, whereas the
four-chord formula gives $|\Phi_N(z)|=(\sin(\pi/5)/\sin(2\pi/5))^2
=(3-\sqrt5)/2$. For comparable such primes (available in dyadic intervals
by the prime number theorem in arithmetic progressions), achieving 1% relative
accuracy with probability at least $2/3$ requires at least
$\log(3)/[-\log(1-h)]=\Theta(\sqrt N)$ draws for this estimator.
This only addresses the estimator that samples the correction term by term.

### When is a prime-order magnitude exactly one?

For distinct primes $p,q$, let $N=pq$ and let $r\ge7$ be prime to $N$ and prime.
At any one primitive $r$th root $z$ the following are equivalent:
$|\Phi_N(z)|=1$, and at least one of $p,q$ is $\pm1\bmod r$.
Sufficiency follows by cancellation of chord lengths. For necessity, the equality
$\Phi_N(z)\Phi_N(z^{-1})=1$ propagates to all conjugate roots. The denominator
spectrum $D$ from the sixth-moment calculation above then equals the numerator
spectrum obtained with exponents $1,N$. Their moments give
$p^2+q^2\equiv1+N^2\pmod r$, hence $(p^2-1)(q^2-1)\equiv0\pmod r$.

This is an exact local factor-property test if the evaluator is available.
Even 1% relative error at every conjugate suffices to resolve it by the
rounded Fourier decoder. For each fixed public residue $n\ne0\bmod r$,
both outcomes occur among semiprimes: choose factor residues $1,n$ for equality,
or choose $a$ outside $\{1,-1,n,-n\}$ and use $a,n/a$ for inequality.
Dirichlet's theorem supplies distinct primes in either pair of classes.
At the smaller probe $r=5$, $N\equiv\pm2$ forces one factor to be $\pm1$,
so all four magnitudes are then exactly one from public data.

### How much do all the unit-magnitude flags reveal?

Choose two distinct primes uniformly without replacement from $[X,2X]$.
Let $B$ record the preceding yes/no test for every prime $7\le r\le y$,
where $y=(\log X)^A$ for fixed $A>0$. Then its Shannon entropy in bits is
$H(B)=O(\log y)=O_A(\log\log X)$. Indeed Brun–Titchmarsh bounds the
number of primes in either class $\pm1\bmod r$ in the interval by
$O(X/(r\log X))$ uniformly in this range. The prime number theorem and a
union bound give $\Pr(B_r=1)=O(1/r)$. Binary entropy is therefore
$O((\log r)/r)$, including small primes by enlarging the constant.
Entropy subadditivity and $\sum_{r\le y,\ r\text{ prime}}(\log r)/r
=O(\log y)$ finish the proof without any independence assumption.

Algorithmic consequence on this distribution: suppose an algorithm factors
each input in polynomial time given its true flag vector. Sample another
independent pair of primes in the same interval, compute its flags, run the
algorithm with these guessed flags using the polynomial time cutoff, and verify
by division. Uniform prime samples take expected polynomial time by rejection
sampling with a primality test. For at least a $1-\epsilon$ fraction of inputs,
the probability mass of their true vector is at least $2^{-H(B)/\epsilon}$,
by Markov applied to the surprisal. For fixed $\epsilon>0$, polynomially
many independent guesses therefore suffice for constant success on each
of those inputs. This removes the flags at polynomial overhead for a typical
balanced input in this model. It gives no worst-case simulation, and it does
not cover the full magnitudes or predicates with variable target residues.

### Choosing a short list of probe points from public data

Fix a prime $r\ge7$ coprime to $N$. For each nonzero residue $a$ set
$b=N/a\bmod r$. The candidate denominator spectrum at $z_k=e^{2\pi i k/r}$
is $D_a(k)=|1-z_k^a|^2|1-z_k^b|^2$. Group candidates by the unordered
pair $\{a^2,b^2\}$ (with multiplicity); members have identical spectra.
Distinct groups have distinct sums of squares since their products are fixed.
The sixth-moment identity above thus makes their integer coefficient vectors
different modulo $X^r-1$. Parseval gives
$r^{-1}\sum_k|D_a(k)-D_c(k)|^2\ge1$ for distinct groups.
Since each spectrum lies in $[0,16]$, at least $(1-0.9^2)/256$ of all
indices have difference exceeding 0.9.

A deterministic greedy choice now separates every pair of groups using
$O(\log r)$ points. From the remaining pairs pick an index distinguishing
the most pairs, and remove those it distinguishes. Compute the public spectra
within 0.01 and count a difference above 0.85 as distinguishing.
Every difference above 0.9 is counted, and every counted difference exceeds
0.83 in truth. Averaging removes a fixed fraction of the outstanding pairs
each time. Index zero never distinguishes a pair. The candidate table and
the greedy search have polynomial cost in $r$. One-percent relative magnitude
estimates at just the selected points give denominator estimates within 0.33,
so matching the approximate table to tolerance 0.35 recovers the unique group
(allow another 0.005 for decoder arithmetic). This determines whether *either*
factor is $\pm a\bmod r$ for every target $a$ simultaneously. The public
selection uses only $N\bmod r$; evaluation at the selected points is still open.

### One log-magnitude component decides restricted quadratic residuosity

Take odd distinct primes $p,q$, $N=pq$, and a probe prime $r\equiv1\pmod4$
coprime to $N$. Put $\chi(k)=(k/r)$, $z_k=e^{2\pi i k/r}$, and
$C_r=\sum_{k=1}^{r-1}\chi(k)\log|1-z_k|$. The weighted log-magnitude sum is
$$\sum_{k=1}^{r-1}\chi(k)\log|\Phi_N(z_k)|
=C_r(1-\chi(p))(1-\chi(q)).$$
This follows from the four chords by permuting $k$ by each exponent.
The public constant is nonzero: the Abel-limit Fourier series for
$\log|1-z_k|$, followed by the real quadratic Gauss sum, gives
$C_r=-\sqrt r\,L(1,\chi)$, and Dirichlet nonvanishing applies.
When $(r/N)=+1$, reciprocity says the two hidden signs agree.
The sum is zero precisely when $r$ is a square modulo $N$, and $4C_r$
otherwise. For Jacobi symbol $-1$ the sum is publicly zero.

At $r=5$ a single magnitude already suffices on the Jacobi-positive promise.
The two positive chord lengths are $u=2\sin(\pi/5)$ and $v=2\sin(2\pi/5)$.
Both local symbols positive gives magnitude one; both negative gives
$u^2/v^2=(3-\sqrt5)/2$, since $N\equiv\pm1\pmod5$. Thus even a fixed probe
with 0.01 absolute error decides whether 5 is a square modulo a Jacobi-positive
odd semiprime. This concerns specified small prime radicands. It supplies
neither a reduction from arbitrary radicands nor a factoring algorithm.

### A bounded real norm equation for the fifth-root reading

Under the preceding Jacobi-positive promise with $r=5$, the magnitude is one
exactly when $4N+5y^2=t^2$ for some integer $1\le y\le\sqrt{N/5}$.
In that case there are exactly two such positive $y$, and finding both splits $N$.
Indeed the ring of integers of $\mathbb Q(\sqrt5)$ has class number one
(Minkowski bound $\sqrt5/2<2$). A split prime gives two prime ideals of
norm that prime; an inert prime cannot occur to odd exponent in an element
norm. In the split case the four ideals of norm $N$ each have a totally positive
generator $\alpha$ of norm $N$, adjusting signs with $-1$ and the norm-minus-one
unit $\phi=(1+\sqrt5)/2$. Scaling by powers of the fundamental totally positive
unit $\phi^2$ puts $\alpha/\sqrt N$ between $1/\phi$ and $\phi$ uniquely.
Equality at the endpoints would make $\sqrt N$ an element of the field, impossible
here. Write $\alpha=(t+y\sqrt5)/2$. Then
$|y|=|\alpha-N/\alpha|/\sqrt5<\sqrt{N/5}$ and conjugate ideals pair
opposite signs. Conversely a positive square test gives a generator since
$t,y$ have the same parity; the bound places it in this same interval.

Each witness gives a root $t/y$ of 5 modulo $N$: a prime dividing both $y$
and $N$ would also divide $t$, contradicting squarefreeness. Choosing the
conjugate ideal above a prime flips that local root's sign. Thus the two
positive witnesses yield roots differing in sign at exactly one prime, and
the gcd of their difference with $N$ splits it. For $N=341$ the roots are
37 and 180, with difference gcd 11. Scanning the reduced interval uses
$O(\sqrt N)$ square tests. Unit reduction bounds the search but supplies no
polynomial-bit-time method for finding its two witnesses.

### Cost of a full-period modular sieve for the norm witnesses

Put $Y=\lfloor\sqrt{N/5}\rfloor$. For any prime $r\nmid10N$, let $A_r$
count the residues $y$ for which $4N+5y^2$ is a square modulo $r$, including
zero. With $\chi$ the Legendre symbol modulo $r$,
$$2A_r=r-\chi(5)+1+\chi(-20N).$$
Indeed $\sum_y\chi(4N+5y^2)=-\chi(5)$: for nonzero $c$, counting
$(u-y)(u+y)=c$ gives $\sum_y\chi(y^2+c)=-1$. The polynomial has
$1+\chi(-20N)$ zeros, which require the extra unit weight in $2A_r$.
In particular $A_r/r\ge1/3$.

For any squarefree $M\le Y$ coprime to $10N$, the interval contains
$\lfloor Y/M\rfloor$ full periods. CRT gives at least
$(Y/2)3^{-\omega(M)}$ survivors. Since the product of $k$ distinct primes
is at least $k!$, uniformly $\omega(M)=O(\log Y/\log\log Y)$.
Thus even choosing the primes using $N$ leaves $Y^{1-o(1)}$ candidates for
explicit enumeration as long as the combined period fits the search interval.
For larger combined periods the full-period argument gives no bound.
Checked the exact local count for every nonzero input residue at every eligible
odd prime below 100.

### Simultaneous isolation of the norm witnesses

Assuming GRH for Dirichlet L-functions, all primes $r\le C(\log N)^2$
coprime to $10N$ together remove every false candidate in the reduced interval,
for an absolute constant $C$. For $D=4N+5y^2\le5N$ nonsquare, the
quadratic character of $\mathbb Q(\sqrt D)$ induces a nonprincipal
character on the units modulo $m=40ND$ (its conductor divides $4D$).
Bach's GRH bound for generators of the unit group gives a prime
$r\nmid m$ of size $O(\log^2 m)$ outside its kernel. Thus $(D/r)=-1$.
The same cutoff works simultaneously for all $y$, and a square always passes.
The allowed residue tables can be built from $N$ in polynomial bit time.

There is also an unconditional randomized isolation statement with larger
moduli. Draw independent odd positive $u\le100N$ uniformly and reject a candidate
when the Jacobi symbol $(D/u)=-1$. For each nonsquare $D$, in every full
period modulo $4D$ exactly half the units give $-1$ by quadratic reciprocity
and nonprincipality. Full periods cover at least half the sampling range,
so a draw rejects this $D$ with probability $\Omega(1/\log\log N)$
by the standard lower bound on $\varphi(4D)/(4D)$. Squares never give $-1$.
A union bound over at most $\sqrt N$ candidates shows that
$O(\log N\log\log N)$ draws with a sufficiently large constant isolate
all witnesses with probability at least $0.99$. These Jacobi predicates
are compact to evaluate on a given candidate, but their full residue tables
may be large. Neither isolation statement gives an algorithm to list the
surviving integers in polynomial bit time.

### A fixed menu of real norm equations covers every distinct-prime semiprime

Strip primes at most 5. For $N=pq$ the Legendre symbols at $p,q$ give two
linear functionals on the three-dimensional squareclass space generated by
$2,3,5$ over $\mathbb F_2$ (encode $+1$ by zero). Their joint kernel has
dimension at least one. Thus some $d\in\{2,3,5,6,10,15,30\}$ splits at both
primes, meaning $d$ is a nonzero square modulo both. One may try the entire
fixed menu; knowing the factors is unnecessary to construct it.

For that $d$, in the ring of integers of $\mathbb Q(\sqrt d)$ choose one
prime ideal over each of $p,q$. Their product $I$ has norm $N$.
Minkowski's bound gives an integral ideal $J$ in its inverse class of norm
$c\le\sqrt{\Delta_d}/2\le\sqrt{120}/2<6$. Thus $IJ=(\alpha)$,
with $|\operatorname{Norm}(\alpha)|=cN$ and $1\le c\le5$. Both primes
are coprime to $c$. Multiplication by a fixed field unit balances the two
real embeddings to size $O_d(\sqrt N)$: multiply by a suitable power of a
unit whose first embedding exceeds one until that embedding has magnitude
between $\sqrt{cN}$ and a constant times $\sqrt{cN}$.
Writing $2\alpha=t+y\sqrt d$ therefore gives
$t^2-dy^2=\pm4cN$ with $|t|,|y|=O(\sqrt N)$ uniformly in the fixed menu.
Since $p,q$ divide the right side only once, $y$ is invertible modulo $N$.
At the chosen prime ideals $-t/y$ is the reduction of $\sqrt d$.
Changing the ideal above just $p$ flips the root sign there and preserves it
at $q$, even if the multiplier $c$ changes. A gcd of the difference of the
two recovered roots splits $N$. Therefore enumerating bounded witnesses for
these finitely many conics suffices for every such semiprime. The coverage and
the small multipliers are unconditional; finding the witnesses efficiently
is still open.

### What two-dimensional lattice reduction needs

For $N=pq$ with distinct primes greater than 5, fix a menu entry $d$ and
a root $u^2=d\bmod N$. The lattice $L_u=\langle(N,0),(u,1)\rangle$
has index $N$. Gauss reduction in the positive metric $t^2+dy^2$ returns
a shortest nonzero vector in polynomial bit time using integer scalar products.
The scaled covolume is $\sqrt d\,N$, so the planar Hermite bound gives
$0<|t^2-dy^2|\le t^2+dy^2\le(2/\sqrt3)\sqrt d\,N<7N$.
The strict lower bound uses that $d$ is nonsquare. Hence the norm is $kN$
with $1\le|k|\le6$. A prime dividing $y$ and $N$ would also divide $t$
and then divide $k$, impossible here. The short vector therefore returns
exactly the original root $t/y=u\bmod N$.

There is a converse obstruction for any proposed additive lattice on which
the norm vanishes identically modulo $N$. If it contains $(s,v)$ with
$v$ invertible modulo $N$, polarization against any $(t,y)$ gives
$st=dvy\bmod N$. Since $s/v$ is a unit square root of $d$, this forces
$t=(s/v)y\bmod N$ throughout the lattice. In particular one such lattice
cannot combine two incompatible root choices. If a proposed basis has
second coordinates $y_1,y_2$, compute $g=\gcd(y_1,y_2,N)$. A proper
nonunit gcd factors $N$; $g=1$ gives a vector with second coordinate 1
modulo $N$ by Bezout; $g=N$ forces all coordinates to vanish modulo $N$
by squarefreeness. Thus constructing a nontrivial norm-divisible lattice
already supplies a root or factor before reduction. This applies only to
additive lattices with this exact divisibility property.

### Rational secants from one norm witness

Start at an integral point $(t,y)$ of $t^2-dy^2=kN$ with $\gcd(2dky,N)=1$,
and put $u=t/y\bmod N$. Intersect the conic again with the line through the
point of integer slope $m$ in the $(y,t)$ plane. Write the second point as
$(T/Z,Y/Z)$ with $Z=m^2-d$, $Y=y(m^2+d)-2mt$, $T=mY+(t-my)Z$.
Reduce the homogeneous triple by its common gcd. For each $s=p,q$, the new
ratio $T/Y$ after reduction is $+u\bmod s$ if $m=u\bmod s$ and $-u$
otherwise. Indeed $yY=(my-t)^2-kN$. Off the exceptional residue,
$Y=y(m-u)^2\ne0\bmod s$ and the formulas give $T=-uY\bmod s$.
On the exceptional residue $Y$ has valuation exactly one, $s\mid Z$,
and $s^2\mid T-mY$. Cancellation therefore gives $T/Y=m\bmod s$.

Consequently a secant gives an incompatible root exactly when
$1<\gcd(m-u,N)<N$. For uniform integer slopes modulo $N$ this has probability
$(p+q-2)/N$. The gcd already splits $N$ before the intersection.
Rational slopes $a/b$ with $b$ invertible modulo $N$ have the same criterion
after replacing $m$ by $a/b$ locally (clear denominators by the unit $b^2$).
A reduced denominator sharing just one prime already splits $N$; if divisible
by $N$, the slope is vertical at both primes and gives the opposite signs
at both by the same homogeneous formulas. This accounts for one-step rational
parametrization from a known integral witness.

### Three input-selected fields suffice; seven fixed fields are sharp

Compute the Jacobi signs at $N$ on the basis $2,3,5$. Their kernel in the
three-dimensional squareclass space has dimension at least two. Choose a
two-dimensional plane in the kernel. Its three nonzero classes are the whole
input-specific menu: both hidden primes have identical Legendre signs on
this plane, and a linear functional on a plane has a nonzero kernel vector.
Explicitly, keep all three Jacobi-positive menu entries when there are three;
when all seven are positive, use $2,3,6$. This preserves the previous
small norm multipliers. On the all-positive Jacobi pattern even two entries
can both have negative local signs, so Jacobi data on this basis alone
cannot guarantee a shorter list of its entries.

For comparison, no fixed list of six nonsquare rational squareclasses covers
all semiprimes. In their binary span a uniformly chosen nonzero linear
functional vanishes at each listed class with probability strictly below
one half. Some such functional thus vanishes on at most two listed classes.
A second functional can take value one on both remaining classes, since
two distinct nonzero binary vectors are independent. Their common kernel
misses the list. Any prescribed sign functional occurs at infinitely many
unramified primes by Chebotarev in the multiquadratic extension attached to
a basis of the span. Choose two distinct primes realizing the two functionals.
The same realization justifies the sharpness assertion on the all-positive
Jacobi pattern by taking the two local functionals equal. These bounds
concern field selection, not the cost of producing norm witnesses.

### Extending field selection beyond two prime factors

Let $k\ge2$ bound the number of distinct primes in an odd nonsquare $N$.
Use the first $k+1$ primes as independent squareclasses, first taking gcds
with $N$. In the public Jacobi kernel choose any $k$-dimensional subspace.
On it the hidden Legendre functionals have rank at most $k-1$: the sum of
the rows for odd prime exponents vanishes there and the sum involves at
least one row. Hence some nonzero class among these $2^k-1$ entries splits
at every prime. Its square roots lift to all prime powers by Hensel's lemma.
This covers repeated factors as well. Perfect powers can be detected separately.

Write $P$ for the product of the first $k+1$ primes. Every radicand $d$ is
at most $P$. For each CRT root $u$ the preceding planar lattice gives a
witness $t^2-dy^2=jN$ with $0<|j|\le2\sqrt{P/3}$ and
$t^2+dy^2\le2\sqrt{P/3}\,N$. If $\gcd(y,N)>1$ it already splits $N$,
unless $N$ divides both coordinates; that is impossible for $N>2\sqrt{P/3}$.
Otherwise $t/y$ returns $u$. Two CRT roots differing at just one prime
give a proper factor when $N$ has at least two distinct primes.
For $k\log(k+2)=O(\log\log N)$ the primorial bound gives
$P=(\log N)^{O(1)}$. The complete list of equations is then polynomial
in the input bit length and may be generated given the bound $k$, without
knowing the individual primes or exponents. Finding witnesses is still open.

The original seven fields can all fail on a product of three primes:
for $N=7\cdot11\cdot13$, none of their radicands is a square at all three.
This is a coverage limitation distinct from the cost of solving a selected conic.

### Sharp ambiguity even with the full residue modulo the basis primes

For the first $k+1$ prime generators put $M=8\prod_{i=2}^{k+1}p_i$ and
$V=\mathbb F_2^{k+1}$. On units modulo $M$ the vector of Legendre signs on
these generators defines a surjective homomorphism to $V^*$: choose the
class modulo 8 equal to 1 or 5 and prescribe the quadratic character at each
odd generator by CRT and reciprocity. Fix one unit class $C$ giving a nonzero
sign functional $J$. Every nonzero $v\in\ker J$ occurs as the **unique**
common split class for some squarefree $N\equiv C\pmod M$ with $k$ factors.

Indeed $v^\perp$ is a $k$-dimensional space containing $J$. It has a basis
whose sum is $J$, by applying an invertible linear map to any basis and
its nonzero sum. Choose unit residue classes realizing the first $k-1$
basis rows and take the final class to make their product $C$. Its signs
then give the final row. Linnik's least-prime bound supplies a prime of
size $M^{O(1)}$ in each class. Their independent rows make the primes
distinct. Their product has precisely the claimed one-dimensional common
kernel and has bit length $O(k^2\log(k+2))$.

Hence a field selector restricted to $k$ and this full public residue must
retain all $2^k-1$ possibilities in the chosen squareclass space. Even if
the selector also knows the bit length, some length needs at least
$(2^k-1)/O(k^2\log(k+2))$ entries by pigeonholing these inputs.
This lower bound does not constrain use of other information in $N$ or
radicands outside the specified span.

### One input-dependent conic for every odd non-prime-power input

After square and gcd checks, set $a=\lfloor\sqrt N\rfloor$,
$D=N-a^2>0$, with $\gcd(a,N)=1$. The public conic
$T^2+DY^2=NZ^2$ has the point $(a,1,1)$. Here $-D$ is a known unit
square modulo $N$ regardless of the number of distinct prime divisors.
For any full prime power $h=p^e\parallel N$, $h<N$, there is a primitive
point of polynomial bit length with $\gcd(T-aY,N)=h$.
For existence take $m=a+h$, $Z=m^2+D$, $Y=h^2-N$, $T=mY-hZ$ and
divide the triple by its common gcd. Direct substitution gives the equation.
Before division $v_p(Y)=e$, $h\mid Z$, and $h^2\mid T-mY$, so
after division $T=aY\bmod h$ and $Y$ is a unit there.
At every other prime power dividing $N$, $Y=h^2\bmod q^f$ is a unit and
$T=-aY\bmod q^f$ by substitution. These congruences give the stated gcd.
The raw coordinates have magnitude $O(N^3)$. Conversely any primitive point
whose difference $T-aY$ has a proper gcd with $N$ gives a factor immediately.
Thus a single positive definite binary form with a variable square on the
right removes the field-selection cost. Producing a point with the required
gcd remains the factoring search itself. Example: $N=77$, $D=13$,
$(T,Y,Z)=(-149,-2,17)$ gives gcd 7.

### A smaller denominator on the single public conic

Write $a=\lfloor\sqrt N\rfloor$, $D=N-a^2>0$, $\gcd(a,N)=1$ as above.
For every odd proper prime divisor $p>2\sqrt{D/3}$ there is a point with
$1\le Z\le2\sqrt{D/3}$ and $\gcd(T-aY,N)=N/p$, even if $p^2\mid N$.
For existence take a shortest nonzero vector $(t,y)$ in
$t=-ay\bmod p$, with squared length $t^2+Dy^2$. The planar Hermite bound
gives $t^2+Dy^2=cp$ with $1\le c\le2\sqrt{D/3}<p$.
Thus $p$ divides neither $t$ nor $y$. Put $s=\sqrt{-D}$ and set
$T+Ys=(a+s)(t+ys)^2/p$. Both coefficients are integral because
$(a+s)(t+ys)\equiv y(a+s)(s-a)=-Ny\equiv0\bmod p$.
Taking norms gives $T^2+DY^2=Nc^2$, and direct subtraction gives
$T-aY=-2(N/p)ty$. Hence $Z=c$ has the claimed properties.
If some common coordinate factor also divides $N$, its gcd with $N$ already
splits the input (it is at most $c<p$); otherwise primitive reduction preserves
the extracted divisor. Since $D\le2a$, the denominator bound is $O(N^{1/4})$.
The short-vector lattice in the proof uses $p$. Bounding $Z$ alone gives
no procedure to find $T,Y$ from $N$ within polynomial bit time.

### Harmonic theta coefficient for the denominator-one circle

For the preceding $N=77$ example an integral point is $(-5,-2,1)$:
$25+13\cdot4=77$ and $\gcd(-5+16,77)=11$.

For $N=a^2+1=pq$ odd with distinct primes, define the fourth harmonic
moment $H_N=\frac18\sum_{x^2+y^2=N}\operatorname{Re}((x+iy)^4)$, with the
real part taken after the fourth power. Unique factorization in the Gaussian
integers gives exactly two representations up to sign changes and interchange:
each prime splits, and conjugating just one prime factor gives the other orbit.
There are eight points in each orbit. One representative is $(a,1)$; call the
other $(t,y)$ with $t>y>0$. Since the summand equals $N^2-8x^2y^2$,
$$ (ty)^2=(2N^2-8a^2-H_N)/8. $$
Square roots then give $t+y$ and $t-y$ from $N\pm2ty$, hence both coordinates.
The ratios $t/y$ and $a$ modulo $N$ agree at precisely one prime up to a
global sign, by the two Gaussian-factor choices; $\gcd(t-ay,N)$ splits $N$.
Thus an exact single coefficient of the harmonic theta series suffices here.
The ordinary circle count is always 16 on this family. Extracting the harmonic
coefficient at a composite index in polynomial bit time is the missing step;
the direct sum enumerates the circle points. This observation is restricted
to the stated input family.

### Coarse harmonic readings at several degrees

On the same two-representation family use the normalized sum
$\frac18\sum_{x^2+y^2=N}\operatorname{Re}(((x+iy)/\sqrt N)^{4m})$.
After subtracting the publicly known orbit it gives $c_m=\cos(m\theta)$,
where $\theta=4\arctan(y/t)\in(0,\pi)$. Allow total absolute error 0.001
per residual reading. Only $O(\log N)$ readings with $m=O(\sqrt N)$ suffice.
The known orbit at binary-encoded $m$ is computable by repeated squaring
with $O(\log N)$ bits of working precision.

To see this, find a power of two $h$ with observed $|c_h|\le0.8$ by doubling.
The distance of $\theta$ to $\{0,\pi\}$ is $\Omega(1/\sqrt N)$ because
$y\ge1$ and $t-y\ge1$ (the latter gives
$\tan((\pi-\theta)/4)=(t-y)/(t+y)$). Doubling that endpoint distance
until it first reaches $\pi/4$ gives an angle with absolute cosine at most
$1/\sqrt2$, including the case already between $\pi/4$ and $\pi/2$.
Thus $h=O(\sqrt N)$. Choose the global sign of the angle so $\sin(h\theta)>0$.
For $k=1,2,4,\dots$ estimate $\sin(k\theta)$ by
$(c_{|k-h|}-c_{k+h})/(2\sqrt{1-c_h^2})$ using the noisy readings.
The true and estimated denominating square roots exceed 0.59 and differ by
less than 0.002, so the sine error is below 0.006. Together with $c_k$ this
determines $k\theta$ modulo $2\pi$ within 0.02 radians. At each doubling
lift the measured angle to the multiple-of-$2\pi$ branch nearest twice the
previous lifted angle; the accumulated discrepancy before choosing the branch
is at most 0.06 radians. Dividing the final lift by $k\ge\sqrt N$ gives
angle error at most $0.02/\sqrt N$. Fold to $[0,\pi]$, divide by four,
and round the radius-$\sqrt N$ Cartesian coordinates to recover $t,y$.
This trades coefficient precision for growing harmonic degree. The unknown
operation remains evaluating the normalized sums from $N$ in polynomial bit time.

### Precision barrier for real heat samples, even on circle radii

Consider a black-box radial sum $F(t)=\sum_n b_n e^{-tn}$ for real $t\ge0$.
Suppose only that the shell weights are bounded and supported on sums of two
squares. At $N=a^2+1$ there are two such nonnegative spectra, with target
coefficients differing by 1, whose heat readings differ by at most
$4^{-2m}$ uniformly in $t$, where $m=\lfloor a/32\rfloor\ge1$.
To construct their difference put alternating binomial weights
$(-1)^{j+m}\binom{2m}{j+m}/\binom{2m}{m}$ at the distinct radii
$(a+j)^2+1$, $-m\le j\le m$, and split into positive and negative parts.

For $f(x)=\exp(-t((a+x)^2+1))$ the resulting heat difference is the
normalized $2m$th forward difference at $-m$. On the complex disk of
radius $a/4$ about any real $x\in[-m,m]$ one has
$\operatorname{Re}((a+z)^2+1)>0$, hence $|f(z)|\le1$. Cauchy's bound
and the repeated unit-interval integral formula for finite differences give
an absolute difference at most $(2m)!(4/a)^{2m}/\binom{2m}{m}
\le(8m/a)^{2m}\le4^{-2m}$.
Thus even adaptive real heat queries with independent worst-case absolute
errors of half this size can have identical transcripts on these two spectra.
Recovering the target uniformly to error below $1/2$ needs
$\Omega(\sqrt N)$ bits of absolute precision. This is a black-box bound
with the actual sum-of-two-squares support restriction. The constructed weights
are not asserted to be the harmonic theta coefficients; arithmetic relations
between those coefficients and complex-time queries fall outside the bound.

### Variance of uniform complex-phase extraction on the true circle weights

Let $b_n$ be the normalized degree-$4m$ angular reading on shell $n$,
with axis points and diagonal points removed. Those points do not contribute
on the target family of odd nonsquare semiprimes. Set $F(z)=\sum_{n\ge1}b_nz^n$.
For uniform $U$ on the unit circle and any $0<\rho<1$, the complex estimator
$F(\rho U)U^{-N}/\rho^N$ has mean $b_N$. Orthogonality gives complex
mean-square error $\sum_{n\ne N}|b_n|^2\rho^{2(n-N)}$ for one sample.

Set $\theta=4\arctan(1/2)$. For each prime $l\equiv3\pmod4$ every
representation of $5l^2$ or $25l^2$ scales from 5 or 25, since $l$ divides
both coordinates. The sole off-axis orbits at 5 and 25 are generated by
$2+i$ and $(2+i)^2=3+4i$ respectively. Consequently the two coefficients
are $\cos(m\theta)$ and $\cos(2m\theta)$, at least one of absolute
value at least $1/2$ by the double-angle identity. For $l<\sqrt N/5$
both indices are below $N$, making their radial weights at least one.
All these indices are distinct. The prime number theorem in progressions
gives a complex mean-square error of $\Omega(\sqrt N/\log N)$, uniformly
in the harmonic degree and radius. Independent uniform phases averaged
arithmetically divide this error by the sample count. Thus even with exact
evaluations and axes and diagonals removed, this particular estimator needs
$\Omega(\sqrt N/\log N)$ samples for fixed complex RMS accuracy.
This variance bound does not establish a tail bound or cover structured
quadrature, other estimators, or additional arithmetic subtractions.

### Randomly rotated Fourier grids after removing imprimitive points

On the odd squarefree target family $N=a^2+1$, retaining only points
with coprime coordinates preserves all target points. Let $b_j(n)$ denote
the resulting normalized angular coefficient at degree $4j$.
Average the complex Fourier estimator over $Q$ equally spaced phases on
a common radius with a uniform random initial rotation. The geometric sum
eliminates all indices except $n\equiv N\pmod Q$. Orthogonality in the
rotation leaves variance $\sum_{n\ne N,\ n\equiv N\,(Q)}
|b_j(n)|^2\rho^{2(n-N)}$.

For the two degrees indexed by $m,2m$, take primes $p<N$ congruent to $N$
modulo $L=\mathrm{lcm}(4,Q)$, with $\gcd(Q,N)=1$. Each is $1\bmod4$,
has one primitive orbit, and contributes $\cos^2 u+\cos^2(2u)\ge7/16$
to the sum of variances, since $z+(2z-1)^2\ge7/16$ for $z=\cos^2 u$.
Both radial weights are at least one, even with different radii for the
two degrees. For $Q\le(\log N)^A$ with fixed $A$, Siegel-Walfisz gives
$\gg_A N/(\varphi(L)\log N)$ such primes uniformly for large $N$.
Averaging $B$ independent rotations of this grid for each degree divides
the sum of errors by $B$. Thus fixed joint complex RMS accuracy requires
$BQ=\Omega_A(N/\log N)$ phase evaluations up to a constant factor, since
$\varphi(L)\le4Q$. This bound concerns arithmetic means on a common grid
size at the two degrees and complex mean-square error. It neither assumes
noise in a theta evaluation nor covers arbitrary deterministic quadrature.

### Direct circle evaluator by rational tangents

[circle_tangent_arcs.py](circle_tangent_arcs.py) lists all representations
in $0\le x\le y$ from $N$ alone in $O(N^{1/3}\operatorname{polylog}N)$ bit
operations. Let $R=\sqrt N$, take block width $H\asymp R^{1/3}$ with
$H\le R^{1/3}$, and write $f(x)=\sqrt{N-x^2}$. At each block start $b$
the last rational convergent $p/q$ to $b/\lfloor f(b)\rfloor$ with $q\le H$
has $|q b/\lfloor f(b)\rfloor-p|\le1/H$. Replacing the floor by the true
value changes the slope by at most $2/R$ since $b\le f(b)$ and
$\lfloor f(b)\rfloor\ge1$ (equivalently use $b\le\lfloor f(b)\rfloor$).
On the sector $|f''|\le2\sqrt2/R$. Taylor's theorem bounds the variation
of $px+qf(x)$ from its starting value by $1+2H^2/R+\sqrt2 H^3/R<5$.
Only constantly many integer levels need testing. On a level $px+qy=L$,
$(qx-py)^2=(p^2+q^2)N-L^2$ gives both possible points by an exact
square test and two divisions. There are $O(R/H)$ blocks.
The list suffices for angular evaluation, or directly for the gcd split on
the preceding two-representation family. This improves the coordinate-scan
bound for this evaluator. It remains exponential in input bit length.

### Complexity baseline for circle enumeration and angular evaluation

For $N=a^2+1=pq$ with distinct odd primes, finding the other orbit and
factoring are deterministically equivalent up to polynomial-in-bit-length
postprocessing. Given $p,q$, use CRT for $u=a\bmod p$, $u=-a\bmod q$.
Gauss-reduce the basis $(N,0),(u,1)$. Its shortest nonzero vector $(t,y)$
has squared norm at most $2N/\sqrt3<2N$, and the norm is divisible by $N$,
so it equals $N$. Squarefreeness gives $\gcd(y,N)=1$. Hence the original
gcd decoder recovers $p$. The other direction already follows from any
representative of the second orbit. With both orbits known the normalized
binary-degree angular sums to fixed precision take polynomial bit time by
repeated squaring. In particular the deterministic exponent-one-fifth
factoring algorithm gives an $N^{1/5+o(1)}$ upper bound for this evaluator.
The direct arc algorithm improves on coordinate scanning but is asymptotically
slower than this existing factoring-first route.
[Harvey, Theorem 1.1](https://arxiv.org/abs/2010.05450)

On unrestricted $N$, listing all circle points cannot take polynomial time
in the bit length of $N$ because of output size. For the product of the
first $k$ primes equal to 1 modulo 4 there are $2^{k-1}$ symmetry orbits
by Gaussian factorization, while $\log N=O(k\log k)$ by the prime number
theorem in progressions. This obstruction concerns enumeration only.
For example, on this squarefree family, given a Gaussian prime
$\pi_j$ above each rational factor $p_j$, the signed and ordered angular
sum divided by four equals $\prod_j 2\operatorname{Re}
((\pi_j/\sqrt{p_j})^{4m})$ by independent conjugate choices. It can be
evaluated to fixed absolute precision with polynomially many bit operations
using guard bits for the at-most-$2^k$ product amplification, without listing
the exponentially many orbits.

### Fixed-degree, one-query amplification on unrestricted indices

Define $C(n)=\frac14\sum_{x^2+y^2=n}\operatorname{Re}((x+iy)^4)$
and $A(n)=C(n)/n^2$. The fourfold unit symmetry makes $C(n)$ integral.
Gaussian factorization gives $A(uv)=A(u)A(v)$ for coprime indices,
including vanishing coefficients. For a split prime $r=x^2+y^2$,
$A(r)=2(1-8x^2y^2/r^2)$. A fixed positive proportion of primes
have $A(r)\ge3/2$, by Hecke's prime number theorem for Gaussian primes
in fixed angular sectors (take a narrow sector next to the real axis).

Given $n$, take distinct such primes coprime to $n$ until the exact rational
gain $G=\prod A(r)>n^2$, and let $M$ be their product. This needs
$O(\log(2n))$ primes. At most $\log_2 n$ primes are skipped for dividing
$n$; the fixed-sector prime count ensures scanning to $O((\log(2n))^2)$
asymptotically suffices. Primality, circle enumeration for those small primes,
and all rational comparisons therefore cost polynomial bit time.
The query $nM$ has $O(\log(2n)\log\log(3n))$ bits. One reading of $A(nM)$
with absolute error at most $1/4$ recovers $C(n)$ by multiplying by $n^2/G$
and rounding. This works also at zero or negative coefficients. On the
two-representation family the earlier exact angular moment is $H_N=C(N)/2$.

The query uses the sum divided by four, with no division by the number of
representations. The growing magnitude on the padded input is essential;
a fixed relative error or a constant-error orbit average does not obtain
this rounding guarantee. The evaluator must accept the padded indices,
which generally leave the original semiprime family.

### Two fixed-degree readings separate the hidden local denominators

**Prior result.** The two-index elimination and denominator gcd below
instantiate the Bach–Charles proof strategy (Section 2, equations 1–3).
The repo previously recorded the non-CM density-one theorem and implemented
the weight-two reduction. The Gaussian calculation here checks the odd-weight
CM instance explicitly, including its exact inert-prime exception. The earlier
padding lemma addresses the absolute precision of an unrestricted evaluator.
No composite-index coefficient algorithm follows from either reduction.
Reopen this route on evidence for an evaluator, rather than another change
of eigenform yielding the same elimination.
[Paper](https://arxiv.org/abs/0708.1192) ·
[Prior survey](../../notes/polyimpl_results.md) ·
[Composite-index evaluator audit](../../notes/nativemod_results.md) ·
[Weight-two implementation](../../src/tracedata/reductions.py)

Let $N=pq$ for distinct odd primes, with no supplied circle point. Write
$v=A(N)$ and $w=A(N^2)$ using the preceding normalization.
For a split prime $p=x^2+y^2$, $a_p=A(p)=2-16x^2y^2/p^2$ has reduced
denominator exactly $p^2$. The three Gaussian-factor choices at $p^2$
give $A(p^2)=a_p^2-1$. For an inert prime the corresponding readings
are $A(p)=0$, $A(p^2)=1$.

If both primes split, put $X=a_p^2$, $Y=a_q^2$. Multiplicativity yields
$XY=v^2$ and $X+Y=v^2+1-w$. Solve this rational quadratic using an exact
square root of its discriminant. The reduced denominators of its roots are
$p^4$ and $q^4$; a gcd with $N$ splits it. In the mixed case $v=0$ and
$w=a_s^2-1$ for the split prime $s$, so $\gcd(N,\operatorname{den}(w))=s$.
If both primes are inert then $(v,w)=(0,1)$, and more generally
$A(N^j)$ is zero for odd $j$ and one for even $j$. Consequently this particular
power sequence carries no factor information in that case.

The amplification lemma recovers each of the two exact readings with one
fixed-absolute-error query at a padded input. Coverage now includes every
odd distinct-prime semiprime with at least one prime equal to 1 modulo 4.
The missing algorithm is for the angular evaluator itself.

### What a low-bit coefficient evaluator would actually compute

For odd $n$ put $R=r_2(n)/4$, $s=1$ for a square and zero otherwise,
and $h=(R-s)/2$. There are $h$ off-axis orbits of size eight. Their coordinate
parities are opposite. The integer fourth harmonic coefficient therefore satisfies
$$C(n)=n^2R-16\sum_{\rm off\text{-}axis\ orbits} x^2y^2
\equiv n^2 R-64\,1_{n\equiv5\bmod8}\,h\pmod{256}.$$
Indeed $x^2y^2$ is 4 modulo 16 if the even coordinate is 2 modulo 4
and zero otherwise. The first case occurs exactly for $n=5\bmod8$.
In particular $C(n)=n^2 R\bmod64$; the bound is sharp already at $n=5$.
Conversely $C(n)=(n^2-32I)R+32Is\bmod256$ for that indicator $I$.
The coefficient of $R$ is odd and invertible. Thus these eight bits are
efficiently interconvertible with the ordinary representation count modulo
256 from $n$ alone; they contain no additional angular information.

Even a modulo-8 evaluator has a specific arithmetic burden. For $n=pq=1\bmod4$
with distinct odd primes, $C(n)\bmod8$ is 4 if both primes split and zero
if both are inert, by the two-squares theorem. This decides whether $-1$
is a square modulo $n$ on that promise. Verified the full modulo-256 identity
on all 5,000 positive odd inputs below 10,000 by direct enumeration.
This checks a low-precision modular starting point; it supplies no general
polynomial-time composite-index evaluator.

### The ninth bit detects simultaneous quadratic residuosity of 2

Suppose $N=pq\equiv1\pmod8$ with distinct $p,q\equiv1\pmod4$. Then
$$C(N)\equiv4N^2+256\,1_{p\equiv q\equiv5\bmod8}\pmod{512}.$$
For $p=x^2+y^2$ with even $y$, write $C(p)=2p^2-64u_p$ where
$u_p=(xy/2)^2$. This square is 0 modulo 4 when $p=1\bmod8$ and 1 when
$p=5\bmod8$. Multiply the local formulas and use $p^2=q^2=1\bmod4$
and the equality of the two primes' residues modulo 8. By the supplement
to quadratic reciprocity, the zero correction is precisely the case where
2 has a square root modulo $N$. On this family $r_2(N)/4=4$ identically.

For every fixed $b\ge9$, both outcomes occur with $N=1\bmod 2^b$.
Choose the two prime residues modulo $2^b$ to be $1,1$ or $5,5^{-1}$;
Dirichlet's theorem supplies infinitely many distinct choices.
Thus the eight-bit count equivalence is sharp for any rule using only
the count and a fixed-length binary suffix of $N$. This gives a test of
a proposed evaluator, not an efficient construction of that bit.

### Direct evaluation on a finite complex grid

[circle_fourier_grid.py](circle_fourier_grid.py) takes an unfactored $N$
and computes the fourth angular coefficient. Truncate each one-dimensional
theta polynomial $T_j(z)=\sum_{|x|\le\sqrt N}x^j z^{x^2}$ for
$j=0,2,4$, with constant term 1 for $T_0$. Expanding the fourth power gives
$C(N)=[z^N](T_0 T_4-3T_2^2)/2$. This polynomial has degree at most $2N$.
On the $(N+1)$st roots of unity the Fourier bin of index $N$ has no other
representative in $[0,2N]$. Averaging its demodulated samples therefore
gives the desired integer exactly in exact arithmetic.

There is no exponential precision cost on this grid. For example, evaluate
each unit phase (including the demodulator) to absolute error
$\epsilon=(10000(N+1)^4)^{-1}$ and round subsequent operations to a fixed
absolute grid of that spacing. The theta sums have magnitude at most
$3(N+1)^{(j+1)/2}$, and termwise phase errors and additive roundoffs
sum to at most $10\epsilon(N+1)^{(j+1)/2}$ for each. The product,
demodulation and averaging errors are consequently below $1/4$. Both
integer and fractional bit requirements are $O(\log N)$. The reference
uses mpmath guard bits and conjugate symmetry; its rounding was compared
with exact coordinate sums on 69 inputs. It uses $\Theta(N)$ grid points
and $O(N^{3/2})$ phase terms; FFT convolution can compute the same bin with
$O(N\log N)$ arithmetic operations. This is a direct evaluation baseline,
slower than the tangent-arc method. The grid count is a cost of this
construction, not a general lower bound for complex evaluation.

### A fast individual complex sample by Poisson summation

[circle_poisson_sample.py](circle_poisson_sample.py) evaluates the infinite
raw fourth harmonic series $\sum C(j)\exp(-j/N+2\pi i j\theta)$ at any
rational phase. For $Q=\lfloor\sqrt N\rfloor$ take the last continued-fraction
convergent $a/q$ with $q\le Q$. Then $|q\theta-a|\le1/Q$ (phase modulo one).
Set $w=1/N-2\pi i(\theta-a/q)$. Split the Gaussian lattice sum into residue
classes modulo $q$ and apply Poisson summation. With $H(x,y)=\Re((x+iy)^4)$
the transformed summand has prefactor $\pi^5/(4q^6w^5)$, polynomial $H(h,k)$,
Gaussian $\exp(-\pi^2(h^2+k^2)/(q^2w))$, and the product of complete
quadratic Gauss sums $G(a,h;q)G(a,k;q)$. The Fourier transform has this
simple form because $H$ is harmonic. Completing the squares and using the
classical quadratic Gauss sum evaluation removes enumeration modulo $q$,
including even denominators. Separability reduces the dual sum to three
one-dimensional moments.

The decay coefficient satisfies
$\Re(\pi^2/(q^2w))=\pi^2/(q^2/N+4\pi^2N(q\theta-a)^2)
\ge\pi^2/(1+16\pi^2)$. Thus Gaussian tails, even after the degree-four
weight and a polynomial-in-$N$ prefactor, require only
$O(\sqrt{b+\log N})$ indices per moment for absolute accuracy $2^{-b}$.
Phase reduction and arithmetic take polynomial time in $b$, the bit length
of $N$, and the rational phase input length. The mpmath implementation uses
guard precision, not interval certification. Against independent direct
Gaussian sums the largest discrepancy in 24 tests was below $4\cdot10^{-57}$
at requested 60-bit absolute accuracy. This computes a full infinite-series
sample; the finite-polynomial grid evaluator above uses different samples.
Recovering a single coefficient from few such fast samples is still open.

### Radial digit extraction with an adjustable grid

Let $F(z)=\sum_{j\ge1}C(j)z^j$. Choose any $1\le Q\le N$,
$w=3\operatorname{bitlength}(N)+10$, $B=2^w$, and $\rho=B^{-1/Q}$.
Average $F(\rho\zeta)\zeta^{-N}$ over all $Q$th roots of unity and
multiply by $\rho^{-N}$. Lower alias indices $N-kQ$ contribute integer
multiples of $B$. The upper aliases have total absolute contribution
at most $2N^3\sum_{k\ge1}(8/B)^k<1/8$: use $|C(j)|\le2j^3$ from direct
point counting and $(1+k)^3\le8^k$. Thus rounding and taking the signed
residue modulo $B$ recovers $C(N)$, since $|C(N)|<B/2$.

The scaling factor is $2^{wN/Q}$. Absolute sample errors below
$2^{-\lceil wN/Q\rceil-3}$ suffice even if they align after demodulation.
Hence the uniform precision budget of this construction is
$\Theta((N/Q)\log(2N))$ bits per sample; the product with the sample
count remains $\Theta(N\log(2N))$. This is a tradeoff for the stated
digit-extraction rule, not a bound on algorithms exploiting other identities.

Checked 26 index/grid pairs against exact circle counts with harmonic weights,
using mpmath theta derivatives to evaluate
$F=(\theta_3\theta_3^{(4)}-3(\theta_3'')^2)/32$ at argument zero
and nome $\rho\zeta$. At $N=221$ grids of 1, 14, and 221 samples all gave
$C(N)=-76636$; the binary scaling exponents rounded up were 7514, 537,
and 34, respectively.

### Isolating a shell by a radial derivative

Let $F(z)=\sum C(j)z^j$. Apply $(z\,d/dz)^m$, evaluate at
$z=\exp(-m/N)$, and multiply by $(e/N)^m$. The resulting real sum has
weights $K_m(j)=\exp[-m(j/N-1-\log(j/N))]$ and $K_m(N)=1$.
For $N\ge2$, $m=\lceil64N^2\log(2N)\rceil$ suffices to recover the integer
$C(N)$ from this normalized derivative to additive error $1/4$ by rounding.
Indeed for $0<x<2$ the exponent function $x-1-\log x$ is at least
$(x-1)^2/8$ by its second derivative. The total off-target contribution
from $j<2N$ is at most $32N^4(2N)^{-8}$ using $|C(j)|\le2j^3$.
For $x\ge2$ the exponent is at least $x/8$; from $j=2N$ onward the
majorant $2j^3 e^{-mj/(8N)}$ decays by a factor below $1/2$ at each
step. Both tails together give less than $1/4$.

This order is sharp up to constants for suppressing absolute leakage on
all inputs. At $N=4^k+1$, shell $N-1$ has only the four axis points
and $C(N-1)=(N-1)^2$. Since
$-1/N-\log(1-1/N)\le1/N^2$ for $N\ge2$, suppressing just this term
below $1/4$ requires $m\ge N^2\log(4(N-1)^2)$. This lower bound applies to
absolute leakage, independent of possible cancellation in the signed total.
It does not assert infinitely many semiprimes in this family.
The filter uses one normalized derivative reading, but computing an ordinary
derivative jet through this order visits exponentially many entries in the
input bit length. A fast evaluator for the single high-order derivative
has not been obtained. Numerical checks summed explicit shell coefficients
below $2N$ at $N=5,17,65,257$; the infinite tail is controlled analytically.

### A fixed-order complex pole and an exact sum over one coordinate

[circle_pole_sum.py](circle_pole_sum.py) uses $\eta=1/(8N)$ and weights
shell $j$ by $(i\eta/(j-N+i\eta))^4$. Keep $|x|\le\sqrt N$ and all integer
$y$, with weight $\Re((x+iy)^4)/4$. All target points remain, with filter
weight one. Absolute off-target leakage is below $1/4$:
the absolute weight sum per shell before filtering is at most $2j^{5/2}$
by counting at most two ordinates for each abscissa. Up to $2N$ the
leakage is bounded by $2(2N)^{5/2}\eta^4\,2\zeta(4)$; beyond $2N$
it is at most $32\eta^4\sum_{j>2N}j^{-3/2}$. These bounds suffice even
at $N=1$. Rounding the real part gives $C(N)$.

At fixed $x$ put $s=x^2-N+i\eta$. The identity
$\sum_y(y^2+s)^{-1}=\pi\coth(\pi\sqrt{s})/\sqrt{s}$ and its first three
derivatives sum the entire row: replace $y^2$ by $(y^2+s)-s$ in the
quartic numerator. The distance to every pole in $s$ is at least $\eta$,
and all inverse powers through order four are polynomially bounded in $N$.
This leaves $1+\lfloor\sqrt N\rfloor$ rows by symmetry. A fixed number of
standard elementary-function operations per row with $O(\log(2N))$ guard
bits suffices (equivalently differentiate the closed form symbolically).
The implementation uses mpmath Taylor coefficients without interval
certification. It improves the derivative order, but its row count is
larger than the arc evaluator's block count. Checked against exact shell
enumeration for 1 through 99 and 221, 341, 703, 10001.

### Can one polynomial approximate a long block of pole-sum rows?

There are infinitely many balanced squarefree semiprimes for which the
symmetry-weighted real rows, divided by $N^2$, contain a single interior
spike on the integer interval $[\sqrt N/4,\sqrt N/2]$. Choose split primes
in the same dyadic norm range with Gaussian angles in $(7,9)$ and $(16,18)$
degrees, respectively (Hecke's fixed-sector prime number theorem). Gaussian
factorization gives just two orbits, at angles given by the sum and difference
up to symmetry. The difference angle lies between 7 and 11 degrees; the sum
lies between 23 and 27 degrees. Only the smaller coordinate from the sum
orbit lies in the interval. Its distance to each endpoint is
$\Omega(\sqrt N)$. Its normalized row contribution there is the cosine
of four times the sum angle, of absolute value at least $|\cos92^\circ|$.
All off-shell contributions together have absolute weight below $1/4$ before
normalization by the pole-filter bound.

Consequently any polynomial uniformly approximating the normalized real rows
to absolute error 0.005 on the integer block must have degree
$\Omega(\sqrt N)$. Divide by the signed spike height: for sufficiently large
$N$ this approximates the indicator of one interior integer to error below
1/3. Composing the shifted polynomial with Hamming weight gives a polynomial
approximating the symmetric Boolean function EXACT at that interior weight;
Paturi's approximate-degree theorem gives linear degree in the block length.
This excludes uniform polynomial interpolation on the integer rows, even
when its coefficients can depend on $N$. It does not exclude algorithms
approximating only a block total or identifying special rows arithmetically.

At $N=173\cdot109=18857$, direct evaluation of the complex-pole row formula
on rows 35 through 68 gave normalized contribution about $-0.204182$ at
$x=59$; every other absolute value was below $2.5\cdot10^{-24}$.

### Rectangular contour summation of an interior row block

Continue the symmetry-weighted positive-$x$ row in the variable $z$ using
the polynomial $H(z,y)=z^4-6z^2y^2+y^4$ and the same pole filter as above.
Multiply it by $\pi\cot(\pi z)$ and enclose the integer block in a rectangle
with half-integer vertical edges and horizontal edges at heights $\pm1$.
The integer residues give the block total. On the positive-real side each
additional pole is at $z_y=\sqrt{N-y^2-i\eta}$ (positive real part);
the negative-index ordinate is already included by symmetry. For a block
with edges $a\sqrt N+O(1),b\sqrt N+O(1)$, $0<a<b<1$, its pole count is
$(\sqrt{1-a^2}-\sqrt{1-b^2})\sqrt N+O(1)$. Indeed if $u=\Re z_y$ then
$\Im z_y=-\eta/(2u)$ and $y^2=N-u^2+\eta^2/(4u^2)$.
Each positive-$y$ pole contributes the third derivative at $z_y$, divided
by $3!$, of
$\eta^4 H(z,y)\pi\cot(\pi z)/(z+z_y)^4$.
The block total equals the normalized boundary integral minus these residues.
The contour switch can reduce the constant in the enumeration appreciably.
For fixed interior arc angles, explicit residue enumeration still takes
order $\sqrt N$ terms.

For $N=18857$, the 34 rows from 35 through 68 gave 13 additional poles.
The dominant one was at ordinate $y=124$, corresponding to $59^2+124^2=N$.
At 55 decimal digits, the directly computed block total (real part
$-72604399.0$ to the digits shown) plus the independently computed pole
residues had magnitude below $2.3\cdot10^{-20}$. This last number is a
numerical residual for the boundary term on this input, not a uniform bound
or an independently integrated contour. Aggregating poles without enumerating
their ordinates remains outside this test.

### Changing rational directions cannot shorten a full strip cover asymptotically

Fix an angular interval of positive length and a constant $W>0$. On the
circle of radius $R=\sqrt N$, a strip means any constraint
$c\le ux+vy\le c+W$ with a nonzero integer normal $(u,v)$ and arbitrary
real $c$. Covering the **continuous arc** requires $\Omega(R^{2/3})$ such
strips, even when their directions and offsets are chosen independently for
each input. This matches the earlier $O(N^{1/3})$ rational-tangent cover.

To prove it, set $T=R^{1/3}$. For each normal of length $d\le T$, remove
angles within $\epsilon/(dT)$ of its two radial directions. The number
of integer vectors in the annulus $j\le d<j+1$ is $O(j)$ by covering
them with disjoint unit squares. Hence the removed angular measure is
$O(\epsilon)$, leaving a fixed positive measure for sufficiently small
fixed $\epsilon$. On the remaining set the absolute derivative of
$Rd\cos(\theta-\arg(u+iv))$ is $\gg \epsilon R/T$ for such a normal.
On each of the two monotone semicircles a strip therefore covers remaining
angle of measure $O(WT/(\epsilon R))$, by change of variables, including
when the remaining set is disconnected. For $d>T$ the preimage of any
interval of width $W/(Rd)$ under cosine has total measure
$O(\sqrt{W/(Rd)})$ (integrate the inverse-cosine density at the endpoints).
In both cases a strip covers only $O(R^{-2/3})$ of the retained angular
measure. Summing proves the claim.

Larger strips charged by the number of consecutive levels plus one obey the
same cost bound by subdivision. The proof requires coverage of a real arc;
arithmetic tests which exclude entire regions without covering them, nonlinear
coordinates, and formulas summing many levels at once remain outside its scope.

### Auxiliary quadratics improve the direct arc exponent with a known point

[circle_quadratic_arcs.py](circle_quadratic_arcs.py) takes a known integer
point $z_0$ of norm $N$. In particular $a+i$ is public on $N=a^2+1$.
Write $z=z_0(1+it)^2/(1+t^2)$ for $-1\le t\le1$. This covers a semicircle,
hence every orbit up to negation. Integral points have rational parameter
$t=\Im(z\bar z_0)/(N+\Re(z\bar z_0))$ on this semicircle.
Set $B\ge4N^{3/10}$ within a constant factor of this bound. In each of
$2B$ blocks let $t=(b+v)/B$ with $0\le v\le1$, and put
$U=B^2+(b+v)^2$, $X+iY=z_0(B+i(b+v))^2$. Then $z=(X+iY)/U$.

Use the five coefficient vectors in ascending powers of $v$ for
$U^2,XU,YU,X^2-Y^2,2XY$. Their absolute determinant is
$256N^3 B^{10}$. Indeed the unscaled basis at $z_0=1$, $t=v$ has
determinant 256. Multiplication by $z_0$ on the two first harmonics and
by $z_0^2$ on the two second harmonics contributes $N^3$. Substituting
$t=(b+v)/B$ contributes $B^{-10}$ and clearing $B^4$ in each row gives
$B^{20}$. LLL finds a nonzero integer combination $G$ with coefficient
1-norm at most $2\sqrt5(256N^3 B^{10})^{1/5}<B^4$.
At an integral point $G(v)/U^2$ is an integer, by construction, with absolute
value below one. Hence $G(v)=0$. Extract all rational roots of this quartic,
check the coordinates, and retain distinct orbits. Each fixed-dimensional
block costs polynomial bit time. The full cost is
$O(N^{3/10}\operatorname{polylog}N)$, beating the linear-strip exponent
on the known-point family. This is an asymptotic comparison; the LLL and
quartic steps carry greater overhead. Factoring first still has the better
known exponent $1/5$ on the earlier semiprime family.
Eight supplied-point checks, including $59+124i$, matched exhaustive orbit
enumeration. Run from the repository root using its Python package path.

### Quadratic arcs from the norm alone

The function `orbits_from_norm` in [the quadratic arc implementation](circle_quadratic_arcs.py)
removes the known-point hypothesis with the same $O(N^{3/10}\operatorname{polylog}N)$
bit bound. Use the angular parameter $t=\tan(\theta/2)$ on $0\le\theta\le\pi/4$.
It need not be rational. Take $8N^{3/10}\le B=O(N^{3/10})$ and
$K=16(2B+1)^5$. In the arc lattice approximate only the first harmonic's
radius by $r=\lfloor K\sqrt N\rfloor/K$; keep the second harmonic's
multiplier $N$ exact. Clear the extra common denominator $K$. The previous
determinant becomes $256K^5 r^2N^2 B^{10}\le256K^5N^3B^{10}$.
Thus the reduced row $G(v)$ has coefficient 1-norm below $KB^4/4$.

Write the integer auxiliary polynomial as
$P(x,y)=a+bx+cy+d(x^2-y^2)+2exy$. To bound the error from replacing
$r$ by $\sqrt N$, substitute $v=Bt-j$ in $G/(KB^4)$ on block $j$.
The resulting coefficient 1-norm is at most $(2B+1)^4/4$ by the binomial
theorem. In that polynomial the difference between the constant and quartic
coefficients is $2br$; the sum of the linear and cubic coefficients is $4cr$.
Since $r\ge1$, $(|b|+|c|)/K<1/4$. Hence the auxiliary value on the true
arc has magnitude below $1/2$ and is zero at every integer point.
Each block also checks the transfer inequality directly.

Intersect with the original circle using the integer quartic
$(a+bx+d(2x^2-N))^2-(N-x^2)(c+2ex)^2$.
It cannot vanish identically: $N-x^2$ has simple roots and is not a
rational-function square, and both polynomial pieces cannot vanish for
a nonzero lattice combination. Extract its integer roots and verify the
circle equation. This covers every orbit since $\tan(\pi/8)<1/2$.
Tests on 27 norm-only inputs included empty circles and multiple orbits.
The bound concerns angular evaluation and enumeration, not factoring every
integer represented or deciding arbitrary factoring instances.

### All harmonic degrees and the quarter-power exponent

The norm-only construction generalizes to degree $d$ with $s=2d+1$
basis functions: 1 and the real and imaginary parts of $(x+iy)^j$ for
$1\le j\le d$. On the unit circle parametrized by $t=\tan(\theta/2)$,
clear the denominator $(1+t^2)^d$. Each new numerator is the real or
imaginary part of $(1+it)^{2j}(1+t^2)^{d-j}$. The resulting integer
coefficient matrix is nonsingular by independence of the Fourier harmonics.
Its absolute determinant $D_d$ satisfies $D_d^{1/s}\le4^d$ by Hadamard
and the row coefficient 1-norms. Exact checks for degrees 1 through 6
gave $D_d=2^{2d^2}$ in those cases; the upper bound suffices.

Write $R=\sqrt N$. Choose the number of parameter blocks
$B\ge64R^{(d+1)/s}$ within a constant factor of that bound (integer
power comparisons suffice). Set $K=32s(2B+1)^{2d}$ and use
$r_j=\lfloor K R^j\rfloor/K$ for each harmonic, computable by integer
square root. Substitute $t=(h+v)/B$ and multiply the numerators by
$KB^{2d}$. As in the quadratic case the determinant is
$K^s D_d B^{ds}\prod_j r_j^2$; this uses translation invariance and the
sum $0+1+\cdots+2d=ds$. LLL gives a nonzero polynomial $G$ with
coefficient 1-norm less than $KB^{2d}/4$: after division by $KB^{2d}$
the bound is $\sqrt{s}\,2^{d/2}4^d R^{d(d+1)/s}B^{-d}<1/4$.

For the radius-transfer step substitute $v=Bt-h$ back into
$G/(KB^{2d})$. The resulting numerator has coefficient 1-norm at most
$L=(2B+1)^{2d}/4$. Dividing by $(1+t^2)^d$ bounds the surrogate
trigonometric polynomial by $L$ on the whole real circle since
$\max(1,|t|^{2d})\le(1+t^2)^d$. Each of its sine and cosine coefficients
has magnitude at most $2L$ by Fourier integration. Since $r_j\ge1$, the
integer basis weights are bounded by $2L$ too. Replacing all $r_j$ by
$R^j$ costs at most $4dL/K<1/4$ uniformly. On the block the true
integer-valued auxiliary polynomial therefore vanishes at every lattice
point. Reduce it modulo $y^2=N-x^2$ to $E(x)+yO(x)$, then extract integer
roots of $E^2-(N-x^2)O^2$ and check the circle equation. This elimination
polynomial is nonzero by harmonic independence and the simple roots of
$N-x^2$. It has degree at most $2d$.

The block exponent in $N$ is $(d+1)/(4d+2)=1/4+1/(8d+4)$.
Taking $d=\lceil\log_2(2N)\rceil$ gives $O(N^{1/4})$ blocks, with an
absolute constant: the determinant and LLL losses have already been
accounted for in the factor 64. Dimension, degrees and entry bit lengths
(including $\log K$ and the LLL transformation coefficients) are polynomial
in $\log(2N)$. Standard polynomial-time LLL and rational polynomial
factorization therefore give an $O(N^{1/4}\operatorname{polylog}N)$
bit bound for this theoretical enumerator. The norm-only implementation accepts a harmonic degree and subdivides arcs
until certified. Its full orbit lists matched exhaustive coordinate scans for
$(N,d)=(3,3),(5,4),(9,5),(65,3),(325,2)$.
The algorithm still visits the entire angular domain. A distinct open problem
is to decide from $N$ whether a specified coarse arc contains a qualifying
point, with cost polynomial in the input bits even for empty arcs. This is a direct geometric
bound; it does not supersede the earlier factoring-first baseline on the
semiprime family or establish optimality of quarter-power arc lengths.

### Coarse arc decisions recover the same hidden orbit

On the two-orbit family $N=a^2+1=pq$ above, normalize to $0\le y\le x$.
Define a prefix query to ask whether the orbit other than $(a,1)$ has
$y\le k$. These are genuine arc prefixes because height is monotone in
the first octant. Binary search on $0\le k\le\lfloor\sqrt{N/2}\rfloor$
recovers the exact height in $O(\log N)$ queries. An integer square root
then gives $x$, and the existing gcd decoder splits $N$. Conversely the
factoring-to-orbit construction above answers every prefix query by one
height comparison. Thus polynomial-time exact arc-prefix decisions and
polynomial-time factoring on this family are equivalent under deterministic
Turing reductions. The decision predicate reformulates the earlier
localization problem. A new algorithm would need a way to evaluate it.

### What a coarse cover would have to supply

Suppose a procedure supplies $k$ rational intervals in the half-angle
parameter containing the hidden representative somewhere in their union.
Write $W$ for their total length after merging and clip to the first octant.
At the certified grid resolution $B$ above, at most $BW+2k$ grid cells
meet this union (endpoints may touch two cells). With polynomial-bit
endpoints, we can address these cells directly by multiplying endpoints by
$B$ and rounding. The resulting recovery costs
$O((1+k+BW)\operatorname{polylog}N)$ bit operations beyond generating the
cover. Thus a polylogarithmic list of total width
$N^{-1/4}\operatorname{polylog}N$ suffices. This is a sufficient bound for
this implementation, with no claim of necessity for other algorithms.

A single small-modulus test on height cannot supply such a cover by itself.
For $N=a^2+1$, every integer height $y=1+jM$ passes the test that
$N-y^2$ is a square modulo $M$, witnessed by $a$. Discarding the public
height 1 leaves a progression across the first octant. There
$y=2\sqrt N t/(1+t^2)$ has derivative bounded above and below by
positive absolute constants times $\sqrt N$. Thus when
$M=o(N^{1/4})$, every full interior grid cell at the chosen resolution
has a surviving height for sufficiently large $N$. This applies also to
simultaneous tests whose combined modulus satisfies that bound. It
concerns pruning cells by modular squareness alone.

For odd squarefree combined modulus $M$ coprime to $N$, a density
bound extends the obstruction through $M\le H=\lfloor\sqrt{N/2}\rfloor$.
For each prime $p\mid M$, let $h_p$ count heights passing modular
squareness, including zero as a square, and let $\chi$ be its quadratic
character. Counting $(y-z)(y+z)=N$ gives $p-1$ pairs and thus
$\sum_y\chi(y^2-N)=-1$. Counting the fibers of $x^2=N-y^2$ gives
$2h_p=p-\chi(-1)+1+\chi(N)$, so $h_p/p\ge1/3$.
Direct enumeration checked the identity for all 4,180 nonzero residues
over odd primes below 200.

By CRT at least $M3^{-k}$ heights per period survive for $k=\omega(M)$.
Since $M\ge k!$, we have $k=O(\log N/\log\log N)$. The first $H$
positive heights contain at least $\lfloor H/M\rfloor$ full periods,
covering at least $H/2$ positions. Hence at least $N^{1/2-o(1)}$
heights survive, even after dropping the public height. Each certified
grid cell holds $O(N^{1/4})$ integer heights by the derivative bound,
leaving at least $N^{1/4-o(1)}$ occupied cells. This lower bound is for
the set of cells passing the sieve. A different computation that handles
many surviving cells together would need a separate analysis. Products
larger than the height range have no guaranteed full period here.

### Large moduli can isolate all true heights implicitly

For each independent uniformly random odd $m$ in $[1,8N]$, reject a
height $y$ if the Jacobi symbol $(D/m)=-1$, where $D=N-y^2>0$.
Squares always survive. For nonsquare $D$, quadratic reciprocity gives
a nonprincipal quadratic character on the units modulo $Q=4D$ (its
primitive character comes from the squarefree part of $D$). Half the
units have value $-1$. Full periods cover at least half the sampling
interval since $Q\le4N$. All units are odd, so even the conservative
bound $\varphi(Q)/(4Q)$ suffices for the rejection probability.
For $k$ distinct prime factors, ordering them gives $p_i\ge i+1$ and
$\varphi(Q)/Q\ge1/(k+1)$, with $k\le\log_2 Q$.
Hence $O(\log^2(2N))$ samples with a sufficiently large absolute constant
reject every nonsquare height simultaneously with probability at least
$1-1/N$, by independence and a union bound. Generating this list uses
polynomial bit time and requires no prime search.

For $N=10001$, Python Random seed 3020, denominators
`2*r.randrange(4*N)+1`, the first nine tests left exactly heights 1 and 65
in the first octant, verified by scanning all heights. This shows that
sieve selectivity alone can be achieved. The tests specify the survivors
implicitly. Integer square root already provides exact membership at a
supplied height. To improve recovery one must exploit the modular form
to locate solutions across an interval without scanning its heights.

## Reproduce the principal results

Run these commands in this directory. The lattice and tangent programs use SymPy. The direct disk enumerators are controls with power-of-$N$ running time.

```sh
python fixed_discriminant_split.py
python cyclic_class_queries.py
python affine_parity.py
python bounded_quadratic_roots.py
python bernoulli_moment.py
python reciprocal_range.py
python stationary_log.py
python stationary_threshold.py
python stationary_dual.py
python stationary_cubic.py
python native_phase_evaluator.py
python quartic_sampling_check.py
python stationary_window_reference.py
python polynomial_stream_limits.py
python small_scale_phase_check.py
python idempotent_count.py
python count_precision.py
python idempotent_residues.py
python idempotent_zero_bits.py
python selector_digits.py
python phase_moment_control.py
python crt_range.py
python stationary_hardness.py
python tangent_progressions.py 38942974393
python check_affine_root_hardness.py
python check_single_quadratic_audit.py
python check_cyclic_character_quotients.py
python fixed_cap_carries.py
python theta_hecke_transform.py
```

### Reducing the complex phases modulo two

An explicit finite-field implementation of a primitive phase of order N needs extension degree ord_N(2) for odd N. This can already be large on balanced squarefree semiprimes. Among primes p in [X,2X], every p with ord_p(2) at most B divides the product of 2^j−1 for 1≤j≤B. Its logarithm is O(B²), so there are O(B²/log X) such primes. Taking B=floor(X^(1/3)), the prime number theorem shows that almost every prime in this interval has larger order. For N=pq with distinct primes in the interval, ord_N(2) is a multiple of ord_p(2). Even storing one general field element in a standard basis then costs more than B bits for almost all such pairs. Pairing a primitive phase z with its inverse can reduce the degree by at most two, since z solves T²−(z+z⁻¹)T+1. This bounds explicit phase arithmetic only. A compact computation of a symmetric aggregate could bypass it, and would still need a decoding argument connecting its finite-field value to a factor-sensitive decision.

For the four-root sum S=Σ ζ_N^r over r²=1 mod N=pq (distinct odd primes), the full, unnormalized rational Galois trace gives Tr(S)=4 and Tr(S²)=4(p−2)(q−2). Indeed CRT writes S=(u+u⁻¹)(v+v⁻¹) for primitive local phases of orders p,q. The local traces are −2 in degree one and 2(p−2), respectively 2(q−2), after squaring. CRT multiplies them. The second trace determines p+q=(N+4−Tr(S²)/4)/2. Both integer traces vanish modulo two. Exact Ramanujan-sum checks over all 91 distinct odd prime pairs below 50 agreed. This is a four-root instance of the [earlier trace approach](quadratic-chirp.md#one-normalized-trace-suffices-on-distinct-prime-semiprimes). Computing the second trace efficiently from N remains equivalent to splitting this semiprime.

**All-input reduction using positive trace moments.** For odd n let M_j be the full cyclotomic trace of S^j, where S sums the phases of all roots of one. CRT factors each moment over prime powers. At p^e the local first moment is −2 for e=1 and zero otherwise, by the primitive-root sum. Thus M_1 detects squarefreeness and, when nonzero, gives k=ω(n) from its magnitude 2^k.

For nonsquarefree n the local second moment is 2(p−2) for e=1 or 2φ(p^e) for e≥2 (expand the square and use the primitive-root sum at frequency 2). Consequently gcd(n,M_2) contains every repeated prime. It is proper: the largest prime P dividing n contributes exactly P^(e−1) to M_2, since all other odd prime divisors of every local factor are smaller than P. Recurse on the gcd and quotient, retaining multiplicities.

For squarefree n, remove primes ≤2 bitlength(n) by trial division before querying the residual. For 1≤j≤k+1 set C_j=binom(2j,j) and x_j=4^j/C_j. Every remaining prime exceeds 2j (for n odd and n>1, k+1≤bitlength(n)). Summing the expansion of the 2j-th power over primitive local phases gives p C_j−4^j: precisely the central exponent is zero and each other exponent has local trace −1. Thus M_(2j)/C_j^k gives the value of ∏(p−x) at x_j. The nodes increase strictly since x_(j+1)/x_j=(2j+2)/(2j+1). Rational interpolation and polynomial-time factorization over the rationals recover all primes. Strip 2 separately and finish residual 1 directly. Each trace has polynomial bit length by |M_j|≤n·2^(kj), and recursive splitting has O(log n) nodes. This gives a deterministic polynomial-time oracle reduction for every input. The unimplemented step is computing these positive moments from the public modulus alone.

**One exact moment on squarefree inputs.** Let b be the original bit length, choose j the least power of two strictly above b+1, and strip primes ≤2j by trial division. For squarefree residual n>1 with k prime factors the preceding identity gives M=∏(Cp−4^j), C=binom(2j,j). The factorial valuation formula gives v₂(C)=1 since j is a power of two. Put D=C/2 (odd), A=4^j/2. Each local factor has valuation one, so k=v₂(M) is available from the same query. Write ∏(p−x)=Σ c_i x^i. Then M/2^k=Σ c_i D^(k−i) A^i. Every |c_i|≤2^k n<2^(2b)<A/2. Starting at i=0 with R=M/2^k, recover c_i as the centered residue of R times the inverse of D^(k−i) modulo A, then replace R by (R−c_i D^(k−i))/A. This recovers the polynomial and hence its prime roots in polynomial bit time. The exact moment has O(b²) bits. Checked the decoder on all 1,585 products of one to five distinct primes in [521,600), using the factored moment formula as reference. The squarefree promise matters for this direct decoder. This compresses the queries and supplies no public moment evaluation algorithm.

**Semiprime precision and duplication check.** For distinct odd primes p,q and 2j<min(p,q), put x=4^j/binom(2j,j) and H=M_(2j)/binom(2j,j)^2. Then H=N−x(p+q)+x². All admissible even moments are public affine transforms of M_2, since p+q=(N+4−M_2/4)/2. An interval for H of width W translates exactly to an interval for p+q of width W/x. Enumerating its even integers and checking whether s²−4N is a square takes polynomial time for W/x polynomial in log N. A public baseline substitutes 2√N for s, overestimating H by exactly x(√q−√p)². For balanced factors with q/p bounded away from 1 and j of order log N, this baseline has relative error of order √(log N/N), yet its candidate interval can still span order √N integers. The normalized error in s is independent of j. This identifies the baseline with Fermat's starting estimate and closes moment-order tuning as a distinct source of information on this family.

**Full multiplicative orbit as a factorial replacement.** Suppose a public unit g has order m modulo each of p,q for N=pq (distinct odd primes). The product of X−g^i for 0≤i<m is exactly X^m−1 modulo N, by the distinct roots in each residue field. Its evaluation takes O(log m) modular multiplications. For a uniformly random unit X the proper-gcd probability is α+β−2αβ with α=m/(p−1), β=m/(q−1). Such a shared orbit necessarily has m dividing gcd(p−1,q−1). More generally, even without g, taking any m dividing N−1 gives exactly h(p+q−2−2h) successful unit bases, h=gcd(m,p−1,q−1), since gcd(m,p−1)=gcd(m,q−1)=h. Every successful base must lie in at least one of the two subgroups of order gcd(p−1,q−1). Thus adaptively trying many divisors of N−1 on the same uniform base still has probability at most gcd(p−1,q−1)(1/(p−1)+1/(q−1)). Verified the exact count for 382 modulus/exponent pairs from odd primes below 32. The compressed product recovers the modular powering test. On balanced inputs with small common divisor of the shifted primes its random-base coverage is small. Partial orbits do not have the stated full-orbit product identity.

**Quadratic norm-one groups and the public Lucas exponent.** Fix odd N=pq and D coprime to N. Write ε_r=(D/r) and J=(D/N). The local norm-one groups are cyclic of orders A=p−ε_p and B=q−ε_q (split algebra or quadratic finite field). For E=N−J, reducing E modulo A gives ε_p B, and reducing modulo B gives ε_q A. Hence gcd(E,A)=gcd(E,B)=gcd(A,B)=h. For a uniform norm-one point, every identity-at-one-prime split obtained by trying any divisors of E lies in a union of probability at most h/A+h/B, by cyclicity and CRT. The full-exponent probability is exactly h/A+h/B−2h²/(AB). The repo already implements [strong Lucas arithmetic](../../src/primality/ops.py); this bound concerns the identity tests for these exponents and uniform points.

For almost all prime pairs p,q in [X,2X], all four choices of the signed gcd are simultaneously at most T=(log X)^4. Indeed a common divisor d>T imposes one residue per coordinate for each fixed sign pair. Counting even composite candidates gives at most O(Σ_{T<d≤2X+1}(X/d+1)²)=O(X²/T+X log X) pairs per sign pair, against order X²/log² X prime pairs. Thus even choosing D from N before drawing each fresh uniform point gives at most O(log⁴ X/X) hit probability per trial on this density-one family. Adaptive choice of a deliberately nonuniform point is outside this count.

**Deterministic Lucas parameter menus.** For primes p,q in [X,2X], fix at this scale any shared list of poly(log X) integer pairs (P,Q), each of polynomial bit length in log X, with QD≠0 and D=P²−4Q. Allow selection using the input N=pq and any m dividing E=N−(D/N). The fraction of prime pairs admitting a proper gcd(N,U_m(P,Q)) is at most X^(−1/3) poly(log X).

Take T=ceil(X^(1/3)). The signed-gcd count above excludes at most O(log² X/T+log³ X/X) of the pairs. Discard primes dividing any 2QD; their number is poly(log X). For a remaining proper hit at a prime r, the ratio of the two roots of x²−Px+Q modulo r has order j dividing both m and the local group order. Thus j≤T and r divides U_j. Moreover the integer U_j is nonzero: equality of the j-th powers of the characteristic-zero roots would imply U_m=0 since j divides m, precluding a proper gcd. For each menu entry, multiply the absolute values of all nonzero U_i with 1≤i≤T. The recurrence U_0=0, U_1=1, U_i=P U_(i−1)−Q U_(i−2) bounds the logarithm of this product by O(T² log(2+|P|+|Q|)). Every exceptional prime ≥X costs at least log X in that product. Across the whole list their fraction among primes at scale X is O(T² poly(log X)/X). Combining bounds gives the claim, including parameters that have finite order in characteristic zero. The proof also covers gcds of V_i whenever 2i divides E, using U_(2i)=U_i V_i and, if the global ratio has order dividing 2i, checking the nonzero V_i itself for primes with order loss (exclude primes dividing a nonzero U_j at their smaller order). See the [earlier distinction between random and fixed parameters](../../notes/primality_analysis.md). This is a bound for these Lucas gcd observables only.

**Selfridge's actual stopping rule.** The repo's [Selfridge and strong Lucas routines](../../src/primality/ops.py) choose the first Jacobi-negative D among 5,−7,9,−11,…, then set P=1 and Q=(1−D)/4. For distinct primes p,q in [X,2X], this unbounded search lands in |D|≤y=(log X)/3 except on a fraction exp(−Ω(log X/log log X)). Indeed, for each prime 5≤ℓ≤y the list contains ℓ*=(-1)^((ℓ−1)/2)ℓ. Reciprocity gives (ℓ*/pq)=(p/ℓ)(q/ℓ). For fixed p, missing every such negative test puts q in exactly half the unit classes at each ℓ. With M the product of those primes and k their count, CRT allows φ(M)/2^k classes. By the prime number theorem M≤X for large X and k has order log X/log log X. Counting integers in the allowed classes gives O(X/2^k) candidate q, versus order X/log X prime choices, proving the tail estimate without assuming independent prime residues.

On the short list the preceding deterministic-menu bound applies also to the implementation's last V_(N+1) probe: a local zero gives order dividing 2(N+1), hence local order ≤2h outside the signed-gcd exceptional family. Replace T by 2T in the early-term product. These Selfridge parameters have no characteristic-zero root-of-unity ratio: such a ratio would make 1/Q=2+γ+γ⁻¹ a nonnegative rational algebraic integer; the only possible nonzero integer Q is 1, giving D=−3, absent from the list. Thus no early U_j vanishes. Together the bounds show that the fraction of balanced prime pairs split by parameter selection or by any of the implemented Lucas U,V gcds is exp(−Ω(log X/log log X)). This is an asymptotic upper bound on factor extraction for this stage.

**How many factor signatures do the public Jacobi signs exclude?** Take quadratic characters on the units modulo a common public modulus coprime to N, and let G be the image of their joint sign map. For prime factors p,q let u,v∈G be their signatures and J the known signature of N. Multiplicativity gives v=Ju. Each u∈G is locally compatible with N itself: choose a unit x of that signature and use N/x for the partner. If J is nonidentity, the involution u↦Ju partitions G into |G|/2 disjoint pairs. Any set of signatures guaranteed by these local constraints to contain at least one factor signature must meet every pair, so its minimum size is |G|/2. One character with negative product attains this by selecting its positive half. For J=1 all pairs are singletons and all signatures are needed. This count automatically handles dependencies between discriminants. It concerns searches guaranteed by the signature data alone; interval or global arithmetic restrictions may add information.

For two negative-product characters χ₁,χᵢ, orient the factors by χ₁(p)=+1. The integer χ₁(p)χᵢ(p)+χ₁(q)χᵢ(q) then equals 2χᵢ(p), whereas the public product of the two local terms always equals +1. This explicitly identifies a relative sign an additional evaluator could supply. The identity gives no public construction of that evaluator.

**Relative signs are a quadratic residuosity decision.** For N=pq with distinct odd primes, take units a,b of Jacobi symbol −1. Their positive Legendre signs occur at the same prime exactly when ab is a square modulo N: locally the signs of ab are either (+,+) or (−,−), and CRT gives a square precisely in the first case. Conversely fix any Jacobi-negative anchor a. To decide whether any Jacobi-positive unit y is a square modulo N, ask for the relative sign of a and b=ay mod N. Their product is a²y. A uniformly sampled unit gives an anchor in two trials on average, using only the Jacobi symbol. Thus arbitrary-query relative signs and quadratic residuosity on this modulus are interreducible by one query after setup. For a prescribed list of discriminants the equivalence is restricted to their pairwise products. This connects Selfridge signature pruning to the earlier [Salié phase-weight decision](salie-phase-weights.md); the reduction yields neither a classical evaluator for that decision nor a factor from a decision alone.

**What square relations add to relative signs.** For a promised Blum semiprime (both primes 3 mod 4), include −1 and a Jacobi-negative unit a among k base units. Their local square classes are independent. The map from binary exponent vectors to the two local sign bits thus has kernel dimension k−2. A verified relation supplies a vector in that kernel and a modular square root of its monomial. If the relation vectors span dimension k−2, elimination expresses each base monomial modulo relations uniquely as (−1)^e a^f, determining both local signs after orienting by a. For one target only its reduction to the two anchors is needed. Example: modulo 77 with a=2, the congruences 15²≡−2·3 and 12²≡−2·5 fix 3 and 5 in the same class −2. These two rows, with bases −1,2,3,5, attain rank two.

Retaining each row's root makes this stronger than deciding residuosity. Multiplying roots for a binary row combination and dividing out the base units from paired exponents gives a root of the corresponding square monomial. If a polynomial-time public constructor, given a uniformly random unit square y alone, can supply such a witnessed relation for y with inverse-polynomial probability, it already factors the semiprime in expected polynomial time: generate y=x² with x uniform, recover a root z using only y, and take gcd(x−z,N). Conditional on y and success, x is uniform on four roots and two yield a proper split. Coverage of a fixed factor base supplies no such random-target guarantee. For related but distinct rational-rank requirements see the [prior relation audit](../../notes/zroute_results.md).

**Random-target coverage with known square multipliers.** Fix N=pq (distinct odd primes), a shared factor base of at most (log N)^A primes (fixed A>1), and a polylogarithmic-size menu of unit multipliers r fixed before the uniform unit-square target y is drawn. Even allowing target-dependent rational reconstruction, the probability that some r²y≡u/v mod N with v a unit, 0<|uv|≤N^(1+o(1)), and the squarefree kernel of |uv| supported on the base is at most N^(−min(1/2,1/A)+o(1)). Thus free square factors and balanced numerator/denominator sizes do not remove the loss on this target distribution.

Proof: write z=|uv|=d²s with s squarefree on the base. For fixed σ>max(1/2,1−1/A) below 1, the number of eligible z≤Z is at most Z^σ ζ(2σ)∏(1+ℓ^(−σ)) over base primes ℓ. The log of the product is O(((log N)^A)^(1−σ))=o(log N), even bounding the i-th prime by i from below. Each z gives at most 2τ(z)=N^o(1) signed rational residues, since v can be taken positive. Each fixed unit square multiplier permutes the φ(N)/4 unit squares. Divide the resulting count by φ(N)/4, union-bound the menu, and let σ decrease to the stated endpoint. This bound concerns direct representations of a random target under the specified height and menu. The [smooth construction audit](../../notes/smoothbuild_results.md) separately tracks adaptive multipliers and multistep descent.

**Target-dependent rational multipliers.** Let S be the eligible unit-square residues from the preceding short-rational count, of density ρ in the unit squares. For r(y)=P(y)/Q(y) with degrees at most d and coefficients fixed given N, the probability that a uniform square y yields y r(y)² in S, with P(y),Q(y) units, is at most (2d+1)²ρ. For each output s the local polynomial Y P(Y)²−s Q(Y)² has degree at most 2d+1 and cannot vanish identically at either prime where both polynomials are nonzero: the two terms have opposite valuation parity at Y=0. If either polynomial is identically zero locally there are no eligible inputs. Multiply the two local root bounds by CRT. Any polylogarithmic menu of polylogarithmic-degree rational functions, even selected after inspecting y, therefore preserves the earlier negligible success bound. This counts successful unit representations; discovery of a factor through a nonunit denominator is separate.

For the efficiently evaluated high-degree map y↦y^e with fixed positive odd e, the corresponding multiplier is y^((e−1)/2). The exact multiplicity of each image point on the square subgroup is gcd(e,(p−1)/2) gcd(e,(q−1)/2), so this quantity replaces the degree bound. In particular e=N gives a permutation for p<q≤2p: neither prime divides the other's half-order. Consequently N-th powering leaves the random-target smooth-representation probability exactly unchanged on this family despite its large formal degree.

**Already tried — combining smooth outputs across targets.** The [smooth-construction audit, Theorem EQ1](../../notes/smoothbuild_results.md) and [hidden_root_class_factor](../../src/smoothbuild/core.py) already implement Dixon's hidden-root reduction. With K parity columns, any K+1 successful representations of independently sampled squares give a dependency; there is no full-rank prerequisite. If the constructor saw only the squares, the resulting gcd splits an odd modulus with at least two distinct prime factors with probability at least 1/2. A supplied square multiplier is absorbed into the saved root. The unresolved quantity is the public constructor's cost per success on random targets, including failed calls.

**Fixed-budget relation yield.** For each bit length b below, use balanced_semiprime(b,seed) for seeds 0…3. From Python Random(f'relation-baseline:{b}:{seed}') draw 1,024 uniform unit roots per modulus (randrange(1,N), rejecting nonunits). Test the same least nonnegative squares t directly and via gauss_split(t,N)=(u,v). Use primes ≤b² in both tests, check u≡tv modulo N and require v a unit for a usable split. All 4,096 square targets per size enter the denominator.

| b | Direct smooth t | Smooth u and v | Both methods |
|---:|---:|---:|---:|
| 32 | 151 | 1,206 | 46 |
| 48 | 14 | 252 | 3 |
| 64 | 0 | 42 | 0 |
| 80 | 0 | 2 | 0 |
| 96 | 0 | 1 | 0 |

This measures relation yield per target for the existing constructors; it is neither a timing comparison nor an asymptotic rate estimate.

**All Euclidean convergents on the same targets.** Start the extended Euclidean algorithm at (N,0),(t,1), retaining each pair (u,v) from (t,1) up to the last positive remainder. Sort by increasing |uv| with ties in original order and test until the first usable relation, with precisely the budget, base, and acceptance conditions above. Columns count targets with a hit within the indicated prefix; the last column includes unsuccessful fraction checks.

| Bits | First | First 4 | First 8 | Full scan | Fractions checked in full scan |
|---:|---:|---:|---:|---:|---:|
| 32 | 942 | 2,368 | 3,183 | 3,892 | 22,572 |
| 48 | 182 | 611 | 986 | 2,056 | 79,579 |
| 64 | 32 | 87 | 144 | 488 | 143,750 |
| 80 | 2 | 12 | 19 | 73 | 190,104 |
| 96 | 1 | 3 | 5 | 12 | 230,186 |

All convergents satisfy |uv|≤N by the consecutive-remainder identity N=u_prev |v|+u |v_prev|. Hence even the full list lies within the earlier random-target short-rational count. Scanning more fractions improved yield per target at every tested size. At 96 bits it cost about 19,182 fraction checks per usable target versus 4,096 for the single Gauss stopping point in this sample. Candidate checks do not measure wall time.
