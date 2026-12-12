# An approximate-rank peak for interior targets

**12 December 2026. Proposed unconditional proof for ordinary Frobenius approximation.** Use the [two-ended order and fixed cut](README.md) with $M=2^n$, $\ell=\lfloor(n-18)/9\rfloor$, $m=2^{2\ell}$. For any fixed $\eta>0$, restrict to odd targets

$$M^2/4\le N\le (1-\eta)M^2.$$

As before, a row is $(d\bmod m,e\bmod m)$, a column is $(\lfloor d/m\rfloor,\lfloor e/m\rfloor)$, and $0\le d,e<M$. The table may optionally impose $1<d<e$ and $d^2<N$. Write $q=2^k$, $W=M^2/2^r$, $P=W\lfloor N/W\rfloor$. A one requires $P\le de<P+W$ and $de\equiv N\bmod q$.

Every path that adds one high or low product bit at a time has a stage $A$ at which every complex matrix $Z$ with $\|A-Z\|_F\le\epsilon\|A\|_F$, $0\le\epsilon<1$, satisfies

$$\operatorname{rank}Z\gg_\eta (1-\epsilon^2)\,2^{n/18}/n^2.$$

The path may depend on $N$. The lower bound charges the full boundary table across this one cut. A constant fraction of squared mass must be retained for the displayed exponential rate. No assertion about a scalar contraction follows.

## Move the frontier

Put $J=2^{\lfloor\ell/2\rfloor}$, $B=m/J$. Stop when either $q=mJ$ or $W=MB$ first occurs. Both thresholds are powers of two. The threshold depths sum to $\log_2(MJ/m)+\log_2(mJ)=n+2\log_2 J<2n$, so every complete path hits one. At that stage $q\le mJ$ and $W\ge MB$. The old prefix threshold was much earlier and allowed an accurate rank-one approximation.

Let $T$ count ones and let $R,C$ be maximum row and column sums. We prove $T/(RC)\gg_\eta J/n^2$. The operator norm squared is at most $RC$ by Cauchy–Schwarz. Projection onto the column space of $Z$ captures at least $(1-\epsilon^2)T$ squared mass and at most $\operatorname{rank}(Z)RC$, proving the claim.

## Uniform area count on a residue grid

For $Q=\max(m,q)$ or $Q=q$, fix **any** residues of $d,e$ modulo $Q$. The number of pairs satisfying the prefix in these residues, before enforcing the suffix, is

$$\asymp_\eta W/Q^2.$$

The lower estimate works with the operand restrictions and the upper estimate without them. Here is a proof, since direct interval rounding fails when $W/M<Q$.

Write $D=M/Q$, $b=W/(MQ)$. A lower strip of length $\gg_\eta M$ in $d$ can be chosen just below $\sqrt N$. For example take $\rho=\min(\eta/100,1/100)$, $\sqrt N-2\rho M\le d\le\sqrt N-\rho M$. One of the directions from $N$ to the band endpoints has room at least $W/2$. Starting at $N/d$ in that direction, use an open interval in $e$ of length $\rho W/(4M)$. It stays in the band and above $d$ and below $M$ by the choice of $\rho$. For an upper bound when $r\ge2$ we have $d\ge M/4$ and can use an interval starting at $P/d$ of length $4W/M$. For $r<2$ the whole square suffices for the upper estimate.

Write $d=d_0+Qj$, $e=e_0+Qi$. In the scaled $i$ coordinate we count integers in intervals of length comparable to $b$ starting or ending at

$$ f(j)=\frac{V}{Q(d_0+Qj)}-e_0/Q,\qquad V=N\ \text{or}\ P.$$

There are $\asymp_\eta D$ candidate indices in the lower strip, $O(D)$ in the upper. On either range $f''\asymp 1/D$. For a fixed sign of the interval and $b$ sufficiently large in terms of $\eta$, ordinary rounding suffices. For bounded $b$, use this elementary discrepancy estimate.

* For integer $1\le h\le D$ the sum of $\exp(2\pi i h f(j))$ over any such index interval is $O(\sqrt{Dh})$. Indeed, consecutive phase increments are increasing, spaced $\asymp h/D$, spanning $O(h)$. For $h\ge D/16$ use the trivial bound. Otherwise discard increments within $\lambda=\sqrt{h/D}$ of integers, costing $O((h+1)(1+\lambda D/h))$. On each of $O(h+1)$ remaining monotone pieces between successive integers the sum costs $O(1/\lambda)$ by telescoping the phase differences against $1/(\exp(2\pi i u)-1)$, whose supremum and total variation there are $O(1/\lambda)$. This gives the stated estimate.
* For an interval length $s\le1/2$, periodise an inner and outer triangular tent on the fractional part of $f$. Centre them at the midpoint of the required interval, with radii $s/2,s$ and heights 1,2. Their integrals are comparable with $s$, and their nonconstant Fourier coefficients are $O(\min(s,1/(sh^2)))$ by direct integration. Summing against the preceding bound (also valid trivially beyond $D$) costs $O(\sqrt{D/s})$. For larger bounded lengths split the upper interval into boundedly many pieces and take a fixed subinterval for the lower bound.

In the small-length case $s\gg_\eta b\ge c_\eta J^{-2}$ and $D\ge M/(mJ)$, so $Ds^3\to\infty$ uniformly. The error is $o(Ds)$. Thus both counts have scale $Db=W/Q^2$.

There are $\varphi(q)\asymp q$ compatible pairs of residues modulo $q$, including the single pair for $q=1$. Hence $T\gg_\eta W/q$. A fixed row permits at most $Q/m$ compatible pairs modulo $Q=\max(m,q)$, since for $q>m$ each lift of the first unit determines the second. Therefore $R\ll W/(mQ)$.

## Bounding a column

For a power of two $q\ge2$, two intervals of lengths at most $q$ have at most

$$O\left(|I||I'|/q+\sqrt q\,(1+\log q)^2\right)$$

unit inverse pairs $ab\equiv N\bmod q$, with lengths measured by counts of integers. To check this, expand both indicators in additive characters. For frequencies $u,v$ factor $g=\gcd(u,v,q)$ out of the complete exponential sum with phase $(ua+vNa^{-1})/q$. Away from $(0,0)$ the sum has magnitude $O(\sqrt{qg})$. Indeed, after reducing to $2^j=q/g$, split the unit variable into shifts by $2^{\lceil j/2\rceil}$. The inner sum vanishes unless $(u/g)a^2=(v/g)N\bmod 2^{\lfloor j/2\rfloor}$. At least one coefficient is odd, giving at most four roots at the smaller modulus, each with at most two lifts to the larger half. Restore the factor $g$. For nonzero frequencies divisible by a given $g$, the normalised interval coefficients sum in absolute value to $O((1+\log q)/g)$ by the geometric series bound. Zero coefficients in frequency have magnitude at most one. Excluding the all-zero frequency, sum over dyadic $g$ using $\sum g^{-1/2}=O(1)$. This proves the estimate.

* On the suffix frontier $q=mJ$, the full $m$ by $m$ block has $C\ll m/J+\sqrt{mJ}\,n^2\ll (m/J)n^2$.
* On the prefix frontier $W=MB$, in each $m$ by $m$ block the product strip lies in $O(J)$ squares of side $B$, since $d\ge M/4$ and $P/d$ has bounded derivative there. When $q\le B$, directly counting possible $e$ for each $d$ gives $C\ll mB/q$. For $B<q\le m$, the inverse-pair estimate gives $C\ll J(B^2/q+\sqrt m\,n^2)\ll m^2n^2/(qJ)$ since $J^2\le\sqrt m$. For $q>m$ weaken the column condition to the modulus $m$ and use the same estimate, giving $C\ll mn^2/J$.

In every case $RC/T\ll_\eta n^2/J$. This completes the ordinary approximation argument.

## Optional conditional extension to simultaneous errors

Suppose $A=Z+G+E$ under the [page 6 hypotheses](../../relation-bounds.tex). Explicitly, $Z$ is entrywise in $2^{-b}\mathbb Z$, $G$ is entrywise in $2^a\mathbb Z$ for integers $b\ge0,a\ge1$ with $b/a\to0$, and $\|E\|_F=o(\|A\|_F)$. A large identity can be selected **after seeing the error**. Independently sample each one with probability $p=1/(8RC)$. Each one conflicts with at most $2RC$ others, where a conflict means sharing an endpoint or having a one in a cross position. The expected number selected minus conflicting pairs is at least $7pT/8$. The expected squared error on the selected diagonal and all ordered cross positions, counted with multiplicity, is bounded by

$$ (p+p^2 RC)\|E\|_F^2=o(pT).$$

Indeed each entry occurs in at most $RC$ ordered cross pairs. Subtract this error times a sufficiently slowly diverging weight from the preceding objective. Some outcome still scores at least $pT/2$. Removing at most one selected edge per conflicting pair gives an identity of order at least $pT/2$ with relative norm error $o(1)$. Restrict to the next lower power of two. The [arithmetic tensor preprint's two-error bound](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234-L274) would then give rank at least $2^{n/18-o(n)}$ for $Z$. Only this extension assumes the preprint.

## Verification and limits

[Finite checker](check_interior.py) · [Recorded output](interior-checks.txt) · [Earlier interval work](../../../polylog_factoring_2026_11_29/coupled-divisor-blocks.md)

The checker uses scaled-down cuts, independently enumerates prefix and suffix tables and checks the combinatorial inequalities. At $n=7,N=12287,m=8,J=2$ the joint threshold table is empty (reported ratio zero by convention). These scaled examples do not satisfy the asymptotic parameter choice and cannot certify asymptotic constants. Near the upper corner a fixed interior strip may disappear. A useful next test is to let $\eta$ shrink with $n$ and locate where the mass bound ceases to be exponential. The argument does not give a lower bound for integer factorisation.
