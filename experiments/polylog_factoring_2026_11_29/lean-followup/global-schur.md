# A determinant of elliptic derivatives and the cost of a global witness

The GRH development controls many derivatives along products of minors. Its complementary sharpness theorem chooses the surviving coefficient after fixing the prime. I tested whether taking an entire determinant of commuting elliptic derivatives could make that choice public. In the model below a single randomized evaluation detects the survivor, and there is an exact threshold for guaranteed vanishing. Increasing the width of the determinant does not lower that threshold. [Lean divisibility bound](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/src/New/Derivatives/Vacuum/Divisibility.lean#L246-L263) · [Quantifiers in the sharpness theorem](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/src/New/Derivatives/Sharpness/BoundAttained.lean#L371-L398)

## Threshold and a single public family of tests

Take $m^2$ independent copies of one smooth elliptic curve over a field of prime characteristic $s$. Put its invariant derivation on copy $(i,j)$ and call the resulting commuting operators $D_{ij}$. Define $L_m=\det(D_{ij})$ as a polynomial in these operators. We test regular functions near a product of smooth points. Write $H$ for the Hasse invariant with the chosen differential normalization, so $D_{ij}^s=H D_{ij}$. This is the classical invariant-derivation identity used in the [previous single-curve reduction](../cm-derivative-value.md). Determinants of matrices of commuting derivatives are classical Cayley operators. The elliptic specialization here is a model for the Schur-jet mechanism, with independent elliptic factors and ordinary repeated derivatives. [Caracciolo, Sokal and Sportiello](https://arxiv.org/abs/1105.6270) · [Brion on restricted enveloping algebras, §1.4](https://www-fourier.univ-grenoble-alpes.fr/~mbrion/FiniteGroupSchemes.pdf)

* **Supersingular side.** If $H=0$, the operator $L_m^K$ vanishes on every germ exactly when $K\ge s$, for positive integer $K$. Indeed the $s$th power of the determinant equals the determinant of entrywise $s$th powers, so $L_m^s=0$. For $K<s$, at the product point choose a parameter $v_{ii}$ vanishing there with $D_{ii}v_{ii}\ne0$. Apply $L_m^K$ to $\prod_i v_{ii}^K$. Every nondiagonal permutation term contains a derivative in an unused variable. The diagonal term evaluates to $(K!)^m\prod_i (D_{ii}v_{ii})^K$, which is nonzero.
* **Ordinary side.** If $H\ne0$, then $L_m^s=H^m L_m$. For $j=1+((K-1)\bmod (s-1))$, $L_m^K$ is a nonzero scalar times $L_m^j$. The same diagonal test proves nonvanishing for every $K$. The argument works even if the reductions at the two primes are verified in different residue fields.

A rectangular diagram of width/grade $K$ and height $m$ has total differential order $mK$. Multiplying the number of rows while holding $K<s$ never gives vanishing on all germs. Special functions, other symmetries, and Hasse derivatives need separate analysis.

Choose a public local parameter $v_{ab}$ at each point as above. One family of rational functions tests all possible local monomials at once:

$$
F_T=\prod_{a,b}(1-T_{ab}v_{ab})^{-1}.
$$

At an ordinary prime $q$, $L_m^K F_T(P)$ is a polynomial in the $T_{ab}$ of total degree at most $mj$ for the reduced order $j$ above. Up to the nonzero scalar from reducing $K$, the coefficient of $\prod_i T_{ii}^j$ is exactly the nonzero diagonal test. Over a finite extension of size $Q>2m(q-1)$, a uniformly sampled tuple gives a nonzero value with probability greater than $1/2$ by the polynomial root bound. On the supersingular side all parameter choices give zero for $K\ge p$. For $q>2m$ a random monic quadratic over $\mathbb Z/N$ works with constant probability: modulo $q$ it is irreducible with probability $(q-1)/(2q)$, and conditional on that event independent random coefficient pairs give uniform field elements. Compute the gcd of $N$ and the two coordinates of the output. No test of irreducibility modulo a hidden factor is needed. This presupposes a public smooth model and evaluation point with the stated local behavior, and an evaluation of the high derivative. It resolves the witness-selection step in this model.

## Can point addition compress the determinant?

Consider an integer matrix $A=(a_{ij})$, and the public map from the product to the elliptic curve given by adding $[a_{ij}]P_{ij}$ on the curve. Write this map as $\mu_A$. Translation invariance and the differential of integer multiplication give
$D_{ij}(\mu_A^* f)=a_{ij}\,\mu_A^*(Df)$. The determinant and its powers therefore give exactly

$$
L_m^K\,\mu_A^* f=(\det A)^K\,\mu_A^*(D^{mK}f).
$$

This is a finite-dimensional analogue of using two ways to evaluate the same composite. A nonunit scale $\det A$ is already tested by a gcd. A unit scale preserves the previous high-order scalar derivative problem. With a product of $b$ output curves the same chain rule replaces the symbol by $\det(\sum_{\ell=1}^b a_{ij\ell}D_\ell)$, so a genuinely new shortcut would have to use properties of the remaining observable. The actual Lean seesaw theorem relates automorphic lifts with twist-dependent coefficients and has stronger hypotheses. [Lean seesaw identity](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/src/New/UpperBound/Seesaw/SeesawIdentity.lean#L624-L628) · [Kudla’s seesaw construction](https://wiki.epfl.ch/tan/documents/1984%20kudla-1.pdf)

## Composite-modulus check and cost

Use $y^2+xy=x^3-x^2-2x-1$, $P=(2,-1)$, $v=2y+x$ and $N=55$. The invariant derivation satisfies $Dx=v$, $Dv=6x^2-3x-4$, and $Dv(P)=14$ is a unit. The curve has traces $0$ and $4$ at 5 and 11. With $m=2$ define $W_j(T)=D^j(1-Tv)^{-1}(P)$. The contracted scalar from the public modulus is

$$
\sum_{j=0}^{K}(-1)^j {K\choose j}
 W_{K-j}(T_{11})W_j(T_{12})W_j(T_{21})W_{K-j}(T_{22}).
$$

For each of seven grades the script checks 61 public parameter tuples by CRT and independently enumerates all local tuples to measure how often the test is nonzero. For $T=(1,2,3,4)$:

| Grade $K$ | Nonzero modulo 5 | Nonzero modulo 11 | Value modulo 55 | Gcd |
|---:|---:|---:|---:|---:|
| 4 | 464/625 | 11,640/14,641 | 12 | 1 |
| 5 | 0/625 | 13,040/14,641 | 15 | 5 |
| 55 | 0/625 | 13,040/14,641 | 15 | 5 |

For a fixed tuple the binomial product rule forms the four lists of derivatives through $K$ in $O(K^2)$ base-ring operations, and the final contraction uses $O(K)$. A rolling Pascal row allows $O(K)$ storage; the check caches rows and values for reuse across tuples. The example is compatible with $K=N$ in binary. The reference evaluator still performs work polynomial in the numerical value of $K$. [Run the exact check](global_schur.py)

## What the actual global theorem would require

The Lean result on regular families gives a common normalizing scalar but supplies the sharp multi-index $\gamma$ and indicator class *for each* prime separately. There are twelve slots per infinite place $\tau$. For fixed positive degree $l_\tau$ at every place, the number of possible multi-indices in the stated family is
$\prod_\tau {l_\tau+11\choose11}\ge12^f$, where $f$ is the number of places. This count excludes the additional indicator-class label. The formalized inequalities give $f\ge m^{22}$ and $m^2\ge x$. At a balanced factor scale $x\asymp\sqrt N$, even an unrestricted multi-index label requires $\Omega(N^{11/2})$ bits in the worst case over labels. Counting possible labels bounds exhaustive search and generic fixed-length encodings. A short formula could still select a particular good label. The width-2 contraction above illustrates one way to avoid explicitly selecting local witnesses. [Sharpness](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/src/New/Derivatives/Sharpness/BoundAttained.lean#L371-L398) · [Proof scales](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/src/New/Reduction/Data/Sizes.lean#L60-L126)

In the global proof, short forms and the span/index estimate furnish the upper volume bound, enough forms certify independence, and long forms furnish the lower bound. Their comparison bounds $m$ times a prime-distribution error. Its one-sided, sufficiently-large-$x$ specialization controls a smoothed sum after fixing the modulus and character. Using a small quadratic twist to distinguish hidden primes is already part of the repository’s Dirichlet-GRH reduction. The companion [oriented CM search](oriented-cm.md) specializes a least-prime-in-a-coset bound to choose which factor is inert, allowing a smaller derivative order. The idea of extracting a hidden factor from missing Euler factors of an induced character and from its derivative at zero is also recorded in the [induced-character investigation](../../polylog_factoring_2026_11_27/induced-character-moments.md). The high-grade evaluation cost remains for this determinant construction. [Earlier global comparison](../../polylog_factoring_2026_11_27/rh-multiplicity-transfer.md) · [Three volume estimates combined](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/src/New/Reduction/MainInequality.lean#L78-L108) · [One-sided bound and Dirichlet GRH](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/src/New/Reduction/OneSidedBound.lean#L200-L242)
