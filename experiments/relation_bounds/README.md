# How early can a square dependency appear?

The [research note](relation-bounds.pdf) studies when correlated quadratic-sieve rows can multiply to a square. Read the [LaTeX source](relation-bounds.tex) for the proofs. These are working arguments under review. No result here rules out a fast general factoring algorithm.

## Research questions

| Direction | Starting point | What would improve the result? |
| --- | --- | --- |
| Adaptive sieving | Pages 2–3 bound the supply of dependencies when the candidate list depends on the integer part of $\sqrt N$. | Let a generator choose rows using more information about $N$, with explicit costs or coverage. |
| Exceptional curves | Pages 4–5 classify affine families. The count on all curves assumes the December Vojta preprint. | Resolve nonlinear curves and separate minimal dependencies from trivial products. |
| Tensor cost | Page 6 extends a fixed multiplication cut to simultaneous errors assuming the arithmetic tensor preprint. | Identify which intermediate calculations a constraint evaluator actually has to retain. |

## Research checkpoints · December 12, 2026

The follow-ups give proposed unconditional arguments in restricted settings, with an optional conditional extension in C. The original geometric and two-error statements on pages 4 and 6 remain conditional. No proof here has had external referee review.

### A. [Choosing sieve lists by adaptive residues](tracks/sieve/README.md)

After learning the integer part of $\sqrt N$, let successive residue queries depend on previous answers. If the combined modulus along each path is at most $X^{\theta+o(1)}$ for fixed $0\le\theta<1/2$, the proposed bound excludes every square dependency on almost all inputs for $c<\sqrt{1-2\theta}/2$. Here $c$ is the constant in $\exp(c\sqrt{\log X\log\log X})$ rows. The new proof uses odd valuations and can strip content forced by the queries.

**[Dispersed masks](tracks/sieve/dispersed-masks.md) and [higher moments](tracks/sieve/bounded-gaps.md).** Adaptive queries leaving one hidden bit per pair suffice for the exclusion when $c<1/\sqrt{24}$, or one per triple when $c<1/\sqrt{80}$, after revealing the square-root bucket and the upper bits as specified. Every fixed group width admits some positive constant. When the remaining input count fits inside the row budget, one can instead force a trivial square on every input.

**[Long exposed gaps](tracks/sieve/long-gaps.md).** Arbitrary adaptive masks admit a positive constant when a fixed fraction strictly above half of the bits remain free. At half density we can handle alternating runs of equal length up to $O(\sqrt{\log X/\log\log X})$, even with a phase chosen separately on each leaf.

**Next test.** At larger complete periods the fixed-moment window estimate loses the required saving. Can the restriction to determinant primes improve the rational sum before the separation estimate?

### B. [A minimal five-row conic](tracks/curves/README.md)

The five shifts $0,72,-72,-144,54$ give $\Theta(X^{1/8})$ distinct composite inputs in $[X,2X)$ with a minimal square dependency and proper unit split. At $w=8$ the factors are 1,987 and 8,803. There is no assertion of infinitely many semiprimes. The [sign partition argument](tracks/curves/polynomial-splits.md) explains why the factors are already polynomial in this parameter.

**[Closed cycles and a sharp bound](tracks/curves/closed-cycles.md).** For each fixed rational $K\ne0,D$ and at least five distinct fixed rational offsets, $x=(t^2-D)/(2K)$, $N=x^2-t$ gives at most $O(X^{1/8})$ inputs with a minimal dependency. This matches the conic example. The proof uses Mazur, two rank-zero curve records and Siegel. The symbolic checks do not recompute the ranks.

**[Shifted six-cycle](tracks/curves/shifted-cycles.md) and [five-cycle](tracks/curves/five-cycle.md).** Both attain $\Theta(X^{1/4})$ minimal unit splits on their selected rows, matching the exponent of the conditional bound unconditionally for these families. In the five-cycle family the only dependency among offsets 1 through 150 is the cycle itself, except at $O(\log W)$ parameters up to $W$. Yet offset 60 already exposes a factor by gcd. The six-cycle has a singleton at 9600. A [parity rule](tracks/curves/cycle-shortcuts.md) explains why a smooth closed cycle has a rational shortcut.

**[Finite gcd tests on arbitrary fixed curves](tracks/curves/finite-tests.md).** For fixed offsets and useful minimal dependencies, a finite family of affine gcd tests in $x,U=x^2-N$ misses at most $O(X^{1/6})$ pairs on fixed curves. Quadratic tests leave $O(X^{1/8})$. These tests only need degrees two and three respectively in $x$ alone. The proof lifts the square root before applying Siegel. The extension to all inputs for a fixed pattern uses the page 4 Vojta hypothesis.

**[The eighth-power bound is sharp](tracks/curves/hidden-square.md).** Any finite polynomial gcd list misses $\Theta(X^{1/8})$ examples in one family with all eleven positive offsets units. The sole dependency uses $1,5,6,9,11$. An additional square root recovers the factors. One verified semiprime is $53502496630400029$.

**[A strict hierarchy of polynomial gcd tests](tracks/curves/degree-hierarchy.md).** Measured in the bucket $x$ alone, every degree $d\ge2$ beats every fixed finite menu of lower degrees on an explicit family with a minimal two-row dependency at offsets 1 and 2. An elimination test finds the first splitting degree from a given parametrisation. The earlier five- and six-cycles first split at degrees one and two. The two-row construction does not settle the longer-pattern question at higher degrees.

**[What changes with exact division and one square root](tracks/curves/parameter-recovery.md).** The eleven-offset example defeats finite menus of rational functions too. On the fixed curves, allowing one square root of an affine function of $x,U$ together with rational arithmetic leaves $O(X^{1/12})$ useful pairs outside the resulting shortcuts. For the polynomial families in the proof, a rational inverse recovers the parameter up to at most one quadratic ambiguity. This is a result about access to a known family, with no bound on discovery cost.

**[Discovering a parabola from the input alone](tracks/curves/discover-parabola.md).** For a useful unit split on at least five offsets of size at most $H$, assume the base point lies on a rational parabola on which the row product is a square up to a constant and at most one linear factor. The [decoder](tracks/curves/discover_parabola.py) needs only $N$. The proposed bit cost is polynomial in $\log N$ for $N>H^C$ with an absolute, unoptimised $C$. The curve and offsets may vary. A rank-five relation lattice recovers the equation, and a forced path and a quartic calculation handle the hidden square. For $H=X^{o(1)}$ this entire class covers at most $X^{1/4+o(1)}$ inputs. The [checks](tracks/curves/discovery-checks.txt) include an independently certified 120-bit semiprime and a 56-bit failure of curve recovery.

**[Recovery in every fixed polynomial degree](tracks/curves/fixed-degree-recovery.md).** Under the analogous birational polynomial promise, four full-degree rows suffice for a proposed polynomial bit algorithm from $N$ alone when $N>H^{C_d}$. Five distinct offsets guarantee four full rows. A deformation argument bounds the coefficients. For $d\ge3$, at most $O_d(\sqrt p)$ possible unmatched roots survive modulo a good prime $p$, even allowing every residue as an offset. Lattice interpolation recovers a list containing the rational root. The [checks](tracks/curves/rigidity-checks.txt) include a 716-bit two-row recovery control and a four-row cubic attaining $\Theta(X^{1/6})$ minimal useful splits. The latter already gives a divisor by $\gcd(x+1,N)$.

**[Infinitely many minimal five-row cubics](tracks/curves/cubic-five.md).** Pairing the linear row with a cubic produces infinitely many distinct offset patterns. Each gives $\Theta(X^{1/12})$ useful inputs missed by any fixed finite menu of rational gcd tests. In any fixed finite rational window containing those rows, they give the only dependency outside finitely many parameters. One affine square root still recovers the parameter. [An unpaired linear row](tracks/curves/cubic-star.md) forces an extra integer square row under the stated assumptions. The [checks](tracks/curves/cubic-five-checks.txt) include certified semiprimes in both cases and recovery from an 876-bit input alone.

**[The affine square-root bound is sharp](tracks/curves/nodal-cubic.md).** Infinitely many five-row patterns on cubic curves with a quadratic remainder defeat any fixed finite menu of rational gcd tests with one exact affine square root on $\Theta(X^{1/12})$ inputs per family. One quadratic radicand suffices. The rows have two components of sizes three and two, each with negative product. [Exact checks](tracks/curves/nodal-cubic-checks.txt) include a 465-bit certified semiprime.

**[Connected patterns at the midpoint](tracks/curves/connected-nodes.md).** If the degree-dropping label is the midpoint of the two labels through the node, only finitely many normalised connected five-row candidates remain. Four elimination curves have genus at least two. The fifth case is excluded by a two-isogeny descent.

**[Connected patterns away from the midpoint](tracks/curves/offcentre.md).** The cross incidence type contains an elliptic curve with an explicit point of infinite order. This gives infinitely many inequivalent connected five-row patterns attaining the affine square-root bound. A mod-17 test excludes extra fixed dependencies outside a logarithmic exceptional set. The [checks](tracks/curves/offcentre-checks.txt) certify a semiprime at $w=1717$.

**[Testing the 28 open RSA puzzles](tracks/curves/rsa-audit.md).** Every signed row window from $-4096$ through $4096$ has full square-class rank. Exact lattice bounds also exclude all integer equations through the bucket of total degree at most three and height below $2^{152}$ across the sample. Local tests exclude the three specified cubic subfamilies even at unbounded offset size. Arbitrary patterns outside the windows remain open.

**[Explicit lower bounds on the largest offset](tracks/curves/offset-bounds.md).** Under the polynomial square identity with at most one unmatched root, two fully paired rows that do not meet force the degree-dropping label to have denominator at most $4H$. Interpolating on the row lines turns this into a rational approximation test. On RSA-1024 any minimal parabolic support of at least five rows requires $H>2^{61}$, and individually squarefree cubic rows require $H>2^{40}$ at the same minimum support size. The [28 exact checks](tracks/curves/offset-checks.txt) include separate bounds for integral degree drops and nodes. Isolated square products remain outside the test.

**[Connected cubics with tangencies](tracks/curves/tangent-cubics.md).** For any connected support of at least five rows under the polynomial identity, a walk between row lines gives an explicit denominator bound even when only one fully paired cubic is guaranteed. For RSA-1024 the [checks](tracks/curves/tangent-checks.txt) give $H>2^{70}$ for connected cubics with integral drop, $H>2^{25}$ for the nodal tail and $H>2^{17}$ for the fork. The general estimate is much weaker.

**[Literature comparison](tracks/curves/prior-art.md).** Five labels and infinity form a classical Kummer plane. The five-cycle realises Humbert's pentagon configuration. The explicit arithmetic bounds are a candidate contribution, with no priority claim.

**[Coverage by rational curves](tracks/curves/rational-coverage.md).** For offsets up to $(\log X)^A$, at most $X^{1/4+o(1)}$ inputs lie on nonlinear plane curves of degree up to $o(\log X/\log\log X)$ with a genus-zero lift to the square-product cover. This allows any number of rows from five up, arbitrary poles, disconnected patterns and choices depending on the input. The five-cycle attains the exponent on general integers. [Checks](tracks/curves/coverage-checks.txt) cover two and three poles and the component count.

**[Five-row concentration without a curve hypothesis](tracks/curves/five-row-concentration.md).** For minimal square products with positive offsets up to $X^{o(1)}$, the page 3 exponent of $1/2$ improves by a positive constant outside one regime. All ten pairs must share good odd-valuation primes with product within $X^{1/8\pm\epsilon}$ per pair, and at least eight pairs must each carry a prime at least $X^{1/8-\epsilon}$. The saving depends on fixed $\epsilon>0$. [Checks](tracks/curves/concentration-checks.txt) cover the weights, common factors and modular identities.

**[A logarithmic saving including the balanced case](tracks/curves/five-row-sieve.md).** For fixed positive offsets the proposed count for minimal five-row products is at most $\sqrt X/(\log X)^{4-o(1)}$. Across every choice up to $H\le(\log X)^c$ with fixed $c<2/3$, the count is $o(\sqrt X)$. This uses quantitative concentration and a simultaneous quartic test on the other four rows. [Checks](tracks/curves/five-sieve-checks.txt) cover stability, local counts and the larger-sieve inequality.

**[A fifth logarithm from another pair of rows](tracks/curves/fifth-prime.md).** A large prime shared away from the first row divides a prescribed shift of its value. The multiplicative large sieve improves the proposed count for fixed positive offsets to $\sqrt X/(\log X)^{5-o(1)}$, and the growing-window range above to $c<5/6$. A matching lower bound applies to the relaxed test only. [Checks](tracks/curves/fifth-prime-checks.txt) compare the projected and simultaneous congruences.

**[A power saving on average over a moving fifth offset](tracks/curves/moving-fifth.md), December 13.** For four fixed offsets and $1\le u\le H\le\sqrt X$ distinct from them, we obtain a proposed upper bound of $X^{o(1)}(\sqrt X+(\sqrt X H)^{7/8})$ on the total number of minimal witnesses. At $H=\lfloor X^{1/14}\rfloor$ the mean is at most $X^{3/7+o(1)}$. A separate mean-square argument proves the [cancellation target (4)](tracks/curves/fifth-prime.md#5-a-sufficient-cancellation-estimate-for-a-power-saving) for most values of one offset outside the distinguished triple in the stated interval range. [Checks](tracks/curves/moving-fifth-checks.txt) cover frequencies, edge products and moving-label collisions.

**[When can two fifth offsets work?](tracks/curves/fifth-completions.md)** For four fixed anchors and two distinct fixed completions, the shared inputs number at most $X^{1/4+o(1)}$, including isolated values. A family with completions 180 and 3380 attains the exponent and exposes a two-row shortcut. On fixed curves at most 186 labels can attain the quarter-power scale for a given set of anchors. Outside the list the fixed-curve count is $O(X^{1/6})$. [Exact checks](tracks/curves/completion-checks.txt) include the conic enumeration and a semiprime where only one completion gives a proper split.

**[Isolation beyond changing a single label](tracks/curves/private-primes.md).** A second prescribed square product sharing any nonempty proper part of five fixed rows costs at most $X^{1/3+o(1)}$ inputs, or $X^{1/4+o(1)}$ with one fixed outside label. The proof bounds prescribed squarefree parts even without a second product. Outside a power-saving set, no replacement using up to $m$ new labels through $X^{(1-\epsilon)/(2m)}$ can work for fixed $m,\epsilon>0$.

**[Private primes on the 28 RSA inputs](tracks/curves/private-primes.md#4-what-happens-on-the-rsa-challenge-inputs).** Each of the [3,670,044 signed rows](tracks/curves/private-window.txt) through $65\,536$ has a prime of odd valuation absent from every other row in its window. For the three anchor sets from the completion tests, [all 84 checks](tracks/curves/private-checks.txt) exclude any positive fifth offset through $2^{80}$. With arbitrary four anchors in the window, such a completion would force a large square divisor on one anchor, at least $2^{270}$ on RSA-1024.

**[Three simultaneous square divisors](tracks/curves/square-divisors.md).** On RSA-1024 a fifth offset through $2^{80}$ completing any four anchors within $\pm65\,536$ would force square divisors of sizes at least $2^{306},2^{262},2^{177}$ on three distinct rows. At most a fraction $2^{-259}$ of 1024-bit integers satisfy the necessary two-row divisibility for this example. A separate $2^{-48}$ bound applies to any completion at that bit length without the measured prime-sharing conditions. The [28 results](tracks/curves/square-divisor-checks.txt) include balanced semiprime counts. These population estimates leave individual membership open.

**[A square divisor on every anchor](tracks/curves/fourth-square.md).** For RSA-1024 each private part $C_i$ satisfies $2^{150}\gcd(C_i,R_u)\le C_i$ for every outside offset $65\,536<|u|\le 2^{80}$. Thus the smallest of four private square divisors must also reach $2^{150}$ in a completion. The three earlier thresholds hold for either sign. A counting argument leaves at most seven exceptional offsets per side per anchor from the sizes alone. The [polynomial certificates](tracks/curves/check_fourth.cpp) exclude all such exceptions, with [separate bounds for all 28 inputs](tracks/curves/fourth-window.txt).

**[Exact private square parts and the limit of the order test](tracks/curves/private-orders.md).** On RSA-1024 the anchors $-51050,34738$ and on RSA-280 the anchor $12322$ have $s_i^2=1$. Each is excluded with any other anchors in the window and one outside row through $2^{80}$ in either direction. [Order certificates](tracks/curves/order-certificates.txt) suffice without resolving the large cofactors. On independently chosen products of two primes in $[Y,2Y)$ the fixed-degree cube-root test can certify at most a $Y^{-2/3+o(1)}$ fraction. When degrees grow linearly with bit length, even a stronger necessary size condition can hold for almost all pairs.

**Next tests.** For a prescribed fifth offset, handle the case of almost $\sqrt X$ different squarefree parts without relying on a second product. Seek pointwise cancellation in the reconstructed buckets. On RSA-1024, extend the exclusions beyond the two degree-seven cases and bound the product of the four smallest remaining squarefree parts from below. At linear degree, control the smallest surviving residue in the order test. Arbitrary four-anchor membership remains open. Control disconnected pairs of tangent rows and reduce the degree-48 equation in the one-anchor case. Determine whether any of the four remaining midpoint cases has an admissible rational point, or whether the other off-centre incidence types also support infinite families. The separate unlifted case of two irreducible cubic sign factors remains open. The fixed-degree polynomial recovery proof gives no uniform complexity as the degree grows and does not cover two-place curves or isolated square values.

### C. [Enforcing multiplication from either end](tracks/tensor/README.md)

For a fixed partition of the operands and any order that appends one prefix or suffix bit at a time, an exact representation of all boundary assignments reaches rank at least $2^{n/9-O(\log n)}$ over any field. A rank-one approximation already defeats the same argument at an early prefix stage under global relative Frobenius error.

**[Interior targets](tracks/tensor/interior.md) and [the upper corner](tracks/tensor/corner-approximation.md).** With $M=2^n$ and the same cut, every two-ended path for odd $M^2/4\le N\le(1-\eta)M^2$ reaches approximate rank $\gg_\eta (1-\epsilon^2)2^{n/18}/n^2$ in relative Frobenius error $\epsilon<1$. Near $M^2$, a complete prefix-first path has nested approximants of rank $O(\epsilon^{-2})$ preserving all final witnesses. Only the extension to simultaneous modular and norm errors uses the arithmetic tensor preprint.

**[Prefix transition](tracks/tensor/prefix-transition.md) and [interleaved orders](tracks/tensor/shrinking-targets.md).** Put $H=M-\sqrt N$. For prefix-first enforcement at small fixed relative error the optimal peak is $\Theta(1+H^2/M)$ in the range $\lceil(M^2-N)/M\rceil^2\le Mm$. For every two-ended path exponential peak rank holds at $H\ge M^{5/9+\delta}$ for fixed $\delta>0$.

**Next test.** Can interleaving beat prefix-first in the gap between powers $1/2$ and $5/9$? Control short sums with large 2-adic discriminant valuation. The results charge full tables. Scalar evaluation remains open.

### Reproduce the follow-ups

From this directory run `python3 verify.py` with Python 3.10+ and SymPy. The symbolic curve scripts require SymPy. The runner compares all thirty-eight outputs to the recorded results. The [rank check](tracks/curves/rsa-audit.md#reproduction) and [private-prime window check](tracks/curves/private-primes.md#verification-and-open-cases) run separately with C++17. The latter needs GMP. [Reproducing the shared-prime graphs and character screen](tracks/curves/square-divisors.md#5-verification-and-next-question) also requires a separate run. The [full overlap audit](tracks/curves/fourth-square.md#5-reproduction) verifies every polynomial independently. The ordinary runner includes the two degree-seven examples and the [private square-part certificates](tracks/curves/private-orders.md#5-reproduction-and-open-cases).

## Reproduce the baseline

Run these commands from this directory with Python 3.10 or later. No third-party Python packages are needed.

```sh
python3 check_relations.py > /tmp/relation-checks.txt
diff -u checks.txt /tmp/relation-checks.txt
```

[Expected output](checks.txt) covers 24,000 input and list combinations, 29 Pell instances and 35 modular line arrangements. These are consistency checks. They do not test asymptotic thresholds. Use `pdflatex relation-bounds.tex` to rebuild the note.

## Prior work in this repository

- [Prime recurrence and singleton removal](../../notes/smoothbuild_results.md) and [the priced valuation model](../../notes/lowerbound_results.md) motivate the first bound.
- [Forced cancellation](../polylog_factoring_2026_11_30/forced-chord-cancellation.md) explains why a square product can still give a trivial gcd.
- [The parity multiplication cut](../polylog_factoring_2026_11_29/parity-multiplication-cut.md) gives the exact identity submatrix used in the approximation argument.
