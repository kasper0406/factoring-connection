# A fixed multiplication cut is expensive along every two-ended bit order

**Research checkpoint, 12 December 2026.** The argument below is elementary and does not depend on the December preprints. It is an AI-generated proof candidate, with no novelty claim. It gives an intermediate representation bound for one specified model of enforcing arithmetic constraints. The model requires all boundary assignments at every stage.

The earlier [parity multiplication cut](https://github.com/kasper0406/factoring-connection/blob/026856012f35175b6a5730ac8e74b467272e25d3/experiments/polylog_factoring_2026_11_29/parity-multiplication-cut.md) gives a large identity at a selected pure modular stage. It left open how interleaving magnitude and modular constraints affects the bound. Here the schedule can depend arbitrarily on the target. A low-bit argument handles schedules that reach the modular threshold first. A different triangular minor handles all remaining schedules. Both use the **same cut**, chosen before the schedule.

## Model and statement

Take $M=2^n$, $M^2/4\le N<M^2$ odd, $n\ge45$. Write

$$
\ell=\lfloor (n-18)/9\rfloor,\qquad m=2^{2\ell},\qquad J=2^\ell,\qquad K=mJ.
$$

Split two $n$-bit operands as $d=x+u,e=y+v$, where $x,y$ are multiples of $m$ and $0\le u,v<m$. Rows are $(u,v)$ and columns are $(x,y)$. Let $A_{r,k}$ indicate agreement of the first $r$ and last $k$ bits of the $2n$-bit product with the corresponding bits of $N$. Equivalently, set

$$
W=M^2/2^r,\quad P=W\lfloor N/W\rfloor,\qquad
P\le de<P+W,\quad de\equiv N\pmod{2^k}.
$$

One may also enforce $1<d<e<M$ and $d^2<N$ at every stage. All the minors constructed below lie within these restrictions.

Start at $(0,0)$ and add one previously untested product bit at a time from either end until $r+k=2n$. At every stage suppose an algorithm represents the current table over a field as $\sum_{j=1}^D f_j(u,v)g_j(x,y)$, with arbitrary functions and possible cancellation. Then

$$
\max D\ \ge\ \frac{2^\ell}{16(3\ell+1)}=2^{n/9-O(\log n)}.
$$

This also bounds exact tensor-network bond dimension products on any separation inducing these rows and columns. Take the first stage with $k=3\ell$ or $r=\ell$. It must occur, and we give minors for both sides of that frontier. Only the inequality $D\ge\operatorname{rank} A_{r,k}$ is needed.

## Suffix reaches its threshold first

Let $k=3\ell$ and $r\le\ell$. Strengthen $r$ to $\max(r,2)$ for locating the minor, giving $P\ge M^2/4$. The whole block chosen below passes this stronger prefix, so its entries retain their values under the original one.

Take $x_0=K(\lfloor\sqrt P/K\rfloor-2)$ and $y_0=K\lceil P/(Kx_0)\rceil$. All $d\in[x_0,x_0+K),e\in[y_0,y_0+K)$ pass the prefix. Indeed $x_0y_0\ge P$ and the product excess is less than $4MK<W$. For the operand bounds use $\sqrt P\le M-M/2^{\ell+1}$, $x_0>\sqrt P-3K$, $P/x_0\le\sqrt P+6K$ and $8K<M/2^{\ell+1}$.

Inside the block write $x=x_0+ms,y=y_0+mt$ with $0\le s,t<J$. For each odd $u$ take $v=Nu^{-1}\bmod m$ in $[0,m)$. Since $K\mid m^2$, the suffix condition now reduces to

$$
 t\equiv -Nu^{-2}s+((N-uv)/m)u^{-1}\pmod J .
$$

This is exactly the line argument of the earlier parity note at the smaller modulus $J$. The odd squares modulo $J$ form the units equal to one modulo eight. Keep one row per distinct slope, giving $B=J/8$ rows. For each slope there are $2^{\ell-j-1}$ other slopes differing by 2-adic valuation $j$ for $3\le j<\ell$, each yielding at most $2^j$ intersections. Including self-intersections, the sum of squared occupancies over $(s,t)$ is at most $BJ(\ell-1)/2$. At some $s$, Cauchy–Schwarz gives at least $2B/(\ell-1)$ occupied $t$ values. Select one row per occupied value to get an identity of that size.

## Prefix reaches its threshold first

Let $r=\ell$ and $k\le3\ell$. Set $Q=\max(m,2^k)=2^j$, so $Q^3\le M/2^{18}$. We first retain rows satisfying a common, possibly stronger, suffix. The moving high chunks will then realize a threshold on the **sum** of the low chunks.

### Many sums in one residue block

For odd $a\bmod Q$, let $b=Na^{-1}\bmod Q$ with both representatives in $[0,Q)$. There are at least $Q/(16(j+1))$ distinct values of $a+b$ modulo $Q$. Indeed, equality with the sum for $a'$ implies

$$
  (a-a')(aa'-N)\equiv0\pmod Q .
$$

For some $0\le i\le j$, we have $a'=a\bmod 2^i$ and $a'=N/a\bmod 2^{j-i}$. Put $s=\min(i,j-i)$. Compatibility requires $a^2=N\bmod 2^s$, with at most four roots, including the small moduli in this upper bound. There are at most $4Q/2^s$ eligible $a$ and at most $2^s$ eligible $a'$ per such $a$. Thus there are at most $4Q(j+1)$ ordered collisions and Cauchy–Schwarz proves the assertion.

Group these pairs by their high multiples $x_0=m\lfloor a/m\rfloor,y_0=m\lfloor b/m\rfloor$. Among $(Q/m)^2$ blocks some block has at least $m^2/(16Q(j+1))$ distinct ordinary sums $w=u+v$, where $u=a-x_0,v=b-y_0$. This count is at least $J/(16(3\ell+1))$. Retain one row per such sum. Every column with $x\equiv x_0,y\equiv y_0\pmod Q$ automatically passes the suffix on every retained row.

### Sweeping the prefix boundary

Choose an integer $H$ with $2H\equiv x_0+y_0\pmod Q$ and $\sqrt P+Q\le H\le\sqrt P+2Q$. For each retained column label $w_*$ choose $z\equiv H-x_0\pmod Q$ nearest to

$$
 Z_* = \sqrt{H^2-P+H(w_*-1/2)} .
$$

Set $x=H-z,y=H+z$. These high chunks have the required residues. Here $M/2\le H<M$, $\tfrac12\sqrt{MQ}\le Z_*\le3\sqrt{MQ}$ and $|z-Z_*|\le Q/2$. Consequently $z>4Q$ and $z\le4\sqrt{MQ}$. As $2Q+4\sqrt{MQ}+m < M/2^{\ell+1}$, every operand pair meets $1<d<\sqrt P\le\sqrt N$ and $d<e<M$.

At any retained row of sum $w$ the difference from the lower prefix endpoint is

$$
 de-P=H(w-w_*+1/2)+(Z_*^2-z^2)+z(u-v)+uv.
$$

The last three terms together have absolute value at most $9Q\sqrt{MQ}<H/4$ by $Q^3\le M/2^{18}$. Moreover $(2m+1)H<W$, so no entry can reach the upper endpoint. Thus the product passes the prefix exactly for $w\ge w_*$. Sorting the rows and columns in increasing order gives a unit lower triangular minor over every field. This completes the proof.

## What the proof leaves open

The conclusion is exact and unconditional for this model. It applies even to schedules chosen after seeing $N$. It does not charge a procedure that skips stages, changes the cut, resolves bits in the middle first, only carries a partial domain after extra pruning, represents entries nonlinearly or computes a contracted scalar directly. In particular it does not lower-bound the complexity of factoring. On a distinct semiprime at the final stage with the stated order restrictions, at most one assignment survives. The entire difficulty of locating that entry can coexist with final rank at most one.

**Audit of the earlier page 6 estimate.** Its error-adaptive identity extraction is sound for the full modular table. The retained $m/8$ slopes occupy a constant fraction of the $m^2/2$ ones. Markov on segment error followed by the collision bound permits choosing the identity after seeing the perturbation. On two sites of distance one the [two-error inequality](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234-L274) specializes to ordinary log rank by matrix equivalence. With $D$ columns of the identity, its entry count is $D^2$, giving a loss $o(\log D)$ under the stated two errors. That remains conditional on the preprint. The mixed-stage minors above can occupy a vanishing part of their full tables, so the global norm-error conclusion cannot simply be transferred to them.

## Counterexample to a straightforward approximate extension

For $0\le r\le\ell$ and $0\le k\le 2\ell$ there is already a rank-one approximation with exponentially vanishing relative Frobenius error. This includes the prefix-first crossing of the frontier. The suffix is a row mask alone, since $2^k$ divides $m$. Let $B$ be the number of rows passing it. Assign a column mask of one precisely to high blocks wholly satisfying the magnitude and operand inequalities. The outer product is an underestimate.

Only $O(M/m)$ blocks meet the active boundaries. Each of the two product hyperbolas is a monotone graph in the square, intersecting at most a constant times the number of grid rows plus grid columns. The linear boundaries satisfy the same bound. The squared error is therefore $O(BM/m)$.

For the denominator, refine the prefix to $r'=\max(r,2)$ using the target and write $P'$ for its lower endpoint, $S=\sqrt{P'}$, $a=M2^{-r'}/128$. The rectangle $S-2a\le d\le S-a$, $S+4a\le e\le S+5a$ lies in the permitted region. Its products are above $P'$ and below $P'+M^2 2^{-r'}$, the upper operand stays below $M$ and $d^2<N$. It contains $\gg(a/m)^2$ full blocks. Hence

$$
\frac{\|A_{r,k}-A'_{r,k}\|_F^2}{\|A_{r,k}\|_F^2}
 \ll \frac{m 2^{2r'}}{M}\le 2^{-5\ell-18}.
$$

The rank-one estimate also respects the two-error format with integer entries and the large modular error set to zero. The expensive exact triangular minor can live entirely in blocks affordable to discard. This does not exhibit a low-rank approximation along a *complete* path.

**Next falsifiable test.** Does every two-ended path still have an exponential peak at *some later stage* under vanishing global relative Frobenius error? A promising witness would need mass spread across many occupied blocks once prefix width is comparable to low-chunk uncertainty. The early exact frontier alone cannot supply that argument.

## Reproduction

Run `python3 check_frontier.py` from this folder. It only uses integer arithmetic and the Python standard library. The checker constructs the minors directly from the target and verifies every selected entry by multiplying the operands. It covers both endpoints and an interior target at each of four sizes. For larger sizes the suffix depths on the prefix frontier are sampled. These fixtures check the algebra and rounding, without testing asymptotic complexity.
