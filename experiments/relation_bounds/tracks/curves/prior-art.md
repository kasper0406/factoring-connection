# Five rows on a Kummer plane

**Literature and repository comparison, 12 December 2026.** The
six-line geometry and the rational double cover with two branch
points have clear precedents. The strongest candidate for a distinct
contribution is the **quantitative arithmetic of the labels**. In the
sources checked I did not find the
[denominator bound from two rows](offset-bounds.md), its
[extension by walking through tangencies](tangent-cubics.md), or
the resulting single-input exclusion with a bound on the largest
integer offset. This is a scoped search, not a priority claim.

## Exact dictionary

Take homogeneous coordinates $[S:U:Z]$. For five finite labels $i$
the double plane associated to the square product has equation
$$
W^2= Z\prod_i (U-iS+i^2Z)
$$
with $W$ of weight three. Its affine chart $Z=1$ is the row equation.
Restrict a finite branch line to the conic
$[S:U:Z]=[2uv:u^2:v^2]$. It becomes $(u-iv)^2$.
The line $Z=0$ gives $v^2$. Thus **all six lines are tangent to a
single conic**. Their finite pair intersections are exactly the
points $[i+j:ij:1]$ used in the row proofs.

This is the classical branch configuration of the Kummer plane
of a genus-two Jacobian. The genus-two double cover of the conic
has branch parameters the five labels and infinity. See
[Sreekantan, §§3.3.2–3.3.3](https://arxiv.org/pdf/1102.1701#page=6)
and [van Geemen and Top, §4](https://sites.unimi.it/vangeemen/0309272.pdf#page=9).
This identification concerns the geometry over an algebraic closure.
A constant twist matters for rational squares. With six finite labels,
homogenisation already has degree six, so there is no extra branch
line. Larger supports need a separate comparison.

**An exact match in the repository.** The [five-cycle](five-cycle.md)
with cyclic labels $120,80,75,96,150$ gives the conic
$$
4800^2(S-60Z)Z+8U^2-86\cdot4800UZ=0 .
$$
Substitute $S=-2(4w^2+43w-30)$ and $U=-4800w$. It passes through
the five consecutive pair intersections and is tangent to the sixth
line $Z=0$ at $[1:0:0]$. The [checker](check_tangent_cubics.py)
tests all ten finite pairs. This is precisely the incidence
configuration in **Humbert's discriminant-five criterion**. In the
dual plane one sees the associated Poncelet pentagon. This is a
reason to avoid claiming discovery of the five-cycle geometry. The
specific integer scaling, minimality, unit tests and shortcut are
further arithmetic questions.

**A distinction for the cubics.** Pull back the branch divisor to the
normalisation of a polynomial base curve. A degree-three polynomial
parametrisation meets $Z=0$ at a single parameter with multiplicity
three. For five full cubic rows with a single unmatched finite root,
the normalised cover branches at that root and infinity. Over the
algebraic closure it is rational. More generally one must add local
orders *on each branch*, including degree losses at infinity. A plane
node can conceal two distinct parameters. Even total order at a plane
point alone is insufficient.

[Birkenhake and Wilhelm, 2003](https://doi.org/10.1090/S0002-9947-03-03238-0)
relate special Kummer-plane configurations to Humbert surfaces. For
the theorem statements used in this comparison see
[Sreekantan's account, Theorem 3.1](https://arxiv.org/pdf/1102.1701#page=7).
A cubic with even residual contacts appears, for example, in the
[discussion of discriminant 16](https://arxiv.org/pdf/2109.03189#page=25).
The two-branch construction is also explicit in
[Sreekantan, §4.2](https://arxiv.org/pdf/2401.01052#page=11).
Thus neither the general idea of pairing contacts nor the rationality
of the resulting two-branch cover is new. An all-even splitting
criterion does not by itself identify the two-branch cubic with
that same Humbert locus.

## Arithmetic comparisons

| Prior direction | What differs in the present question |
|---|---|
| [Pomerance, The Quadratic Sieve Factoring Algorithm](https://math.dartmouth.edu/~carlp/PDF/paper52.pdf) | Congruences of squares and continued fractions are classical. Here the approximation target is $(N-x^2)/(2x)$ and a bound on the denominator is deduced from polynomial contacts. |
| [Yang, Togbé and He, 2011](https://doi.org/10.1016/j.jnt.2011.03.006) | They bound the length of a product of consecutive values of a fixed irreducible quadratic with nonnegative coefficients under a power condition. Our supports can skip indices, have signs and vary with the bucket. We require an identity on the parametrisation. |
| [Büchi's problem for rational functions](https://www.cambridge.org/core/journals/journal-of-the-london-mathematical-society/article/abs/analogue-of-buchis-problem-for-rational-functions/2773B5D94CB46612040820955FABF6CD) | Requiring individual squares is stronger than requiring a square product. A minimal multirow dependency excludes singleton squares among its rows. |
| [Alvanos, Bilu and Poulakis on integral points](https://arxiv.org/abs/0907.2097) | The genus-zero and infinity restrictions furnish context. The offset bound uses an explicit polynomial model with one place at infinity and quantifies the allowed direction of that place. |

## Internal precedents and open work

The comparison used the repository tree, text search on main, and
the current PR's notes. The [earlier novelty audit](../../../polylog_factoring_2026_11_27/literature-novelty-audit.md)
examines other reductions. [Smooth construction](../../../../notes/smoothbuild_results.md)
and [deterministic QS](../../../../notes/detqs_results.md) study the
supply and combination of relations. [Forced chords](../../../polylog_factoring_2026_11_30/forced-chord-cancellation.md)
already distinguish forcing a square from obtaining a useful gcd.
[Live relation search](../../../polylog_factoring_2026_12_01/live-relation-search.md)
uses a graph of partial relations. Here the graph records odd orders
at algebraic parameter values, before specialisation.

Within this project [parabola discovery](discover-parabola.md) already
used tangent discriminants, [fixed-degree rigidity](fixed-degree-recovery.md)
already established qualitative smallness with four full-degree rows,
and [offset bounds](offset-bounds.md) already gave an explicit estimate
for three fully paired cubics with suitable slope control. The new
step is the [signed transfer on tangent rows](tangent-cubics.md).
It gives explicit bounds for connected supports even when only one
fully paired row is guaranteed. It does not improve the scope of the
qualitative rigidity theorem in every direction.

The search covered Kummer planes, Humbert surfaces, Poncelet pentagons,
rational curves with prescribed even contacts, two-point branching,
Büchi sequences, products of quadratic values and continued-fraction
factoring. The exact arithmetic of the [elliptic cross](offcentre.md)
and its fixed-menu separation remains a separate candidate for review.
A useful falsification test is to find an existing quantitative
parametrisation bounding the denominator of the point at infinity in
terms of the six tangent labels. A projective transformation that
moves the designated line at infinity may lose the integer height
bound, so an explicit comparison needs that normalisation.
