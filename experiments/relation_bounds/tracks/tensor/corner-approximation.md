# A complete low-rank approximate path near the largest product

**12 December 2026. Elementary counterexample.** The [exact two-ended bound](README.md) cannot extend to vanishing global relative Frobenius error for **every** odd target, even on tables containing genuine ordered factor pairs. All the approximants below have entries zero or one and fit between the current exact table and the next exact table entrywise.

## Scope

Let $M=2^n$, with a power-of-two block size $m\ge 4$ such that $16m\le M$ and $m^2<M$. In particular these conditions hold at the [preceding checkpoint's cut](README.md#model-and-statement). Assume

$$
M^2-2mM\le N<M^2 .
$$

Read the $2n$ bits of the product from the high end. At depth $r$, let $W=M^2/2^r$ and $P=W\lfloor N/W\rfloor$. Split $d=x+u,e=y+v$, where $x,y$ are nonnegative multiples of $m$ below $M$ and $0\le u,v<m$. The table $A_r$ has row $(u,v)$ and column $(x,y)$, with entry one for $P\le de<P+W$. Optionally also impose $1<d<e<M$ and $d^2<N$ at every depth.

For every $0<\varepsilon\le1$ there are tables $B_r$ with

$$
 A_{r+1}\le B_r\le A_r,\qquad
 \|A_r-B_r\|_F\le\varepsilon\|A_r\|_F,\qquad
 \operatorname{rank} B_r\le 20+512\varepsilon^{-2}.
$$

At the last stage take $B_{2n}=A_{2n}$. The rank bound holds over every field and the norm uses the displayed zero-one values over the reals. In particular $\varepsilon=1/n$ gives a polynomial peak rank and vanishing error. These are simultaneous approximations of the stage tables. We do not require a fixed implicit transition algorithm to evaluate them.

## Block geometry

One column corresponds to a square of side $m$ in the operand plane. The optional fixed operand restrictions give at most eight distinct nonzero column masks. For $1<d$ and $d^2<N$, the allowable $u$ within a block is the full interval, a lower truncation, an upper truncation, or a single doubly truncated interval. Indeed only the blocks at the two endpoints can be partially cut. The test $d<e$ either rejects, accepts or adds the mask $u<v$.

Write $t=W/M$. All points in the product band satisfy $d,e\ge M-2m-t$, since $P>N-W$ and both operands are below $M$. Hence all nonzero columns belong to a corner grid of at most $b=2+\lceil t/m\rceil$ blocks per side. For one threshold $de\ge C$, at most $2b-1$ blocks are mixed. Two different mixed blocks cannot have the same difference of block indices, since every point in the higher block would satisfy the threshold if even one point in the lower block does. This proves the count by monotonicity. Applying it at both endpoints of the band shows that the exact rank is at most $8+4b$, by counting the nonzero column types including the mixed columns.

## Approximation and nesting

When $t<128m/\varepsilon^2$, use the exact table. The preceding rank bound is at most $20+512/\varepsilon^2$. For the other stages $t\ge 8m$ and the prefix band is $[M^2-Mt,M^2)$. Keep a column's fixed operand mask if $xy\ge P$, and set the column to zero otherwise. The result is a subset of $A_r$ of rank at most eight. The next prefix is the upper half of the band, since $N\ge M^2-2mM$. Every next-stage survivor satisfies

$$
 xy > de-2Mm\ge P+Mt/2-2Mm\ge P .
$$

Thus it survives the approximation as well. This also proves nesting at the switch to exact tables. The approximations discard no eventual solution.

For the norm, only $2t/m$ boundary blocks can lose entries, since both operands are at least $M-t$ in the band and $t/m$ is integral here. The squared error is at most $2tm$. For a lower bound on mass, let $a=M-d$ and $b'=M-e$ range over

$$
 t/4\le a<t/2,\qquad t/16\le b'<t/8 .
$$

All $t^2/64$ points pass both the product band and the optional restrictions. Indeed $a+b'<t$, $a>b'$, and $d^2\le (M-t/4)^2\le M^2-7Mt/16<N$. Thus the squared relative error is at most $128m/t$, as claimed.

## Nonempty targets and the remaining question

For odd $1\le b'<a\le m$, take $N=(M-a)(M-b')$. All $\binom{m/2}{2}$ targets are distinct. Reduction modulo $M$ gives $ab'$ exactly because $ab'<M$, then $a+b'$ follows and the ordered deficits are unique. Each is odd, composite, with an ordered witness meeting the restrictions at every stage. At the original cut this gives $2^{4n/9-O(1)}$ examples. No primality of the factors is asserted. The entire corner has vanishing relative density. Membership in this explicit subfamily already exposes its factors via a quadratic equation.

This is compatible with the [exact modular identity obstruction](https://github.com/kasper0406/factoring-connection/blob/026856012f35175b6a5730ac8e74b467272e25d3/experiments/polylog_factoring_2026_11_29/parity-multiplication-cut.md) and with the conditional two-error bound on a full modular stage. The path never passes through a pure nontrivial suffix stage. Rank measures the representation of the table, and this result gives no general scalar evaluation algorithm. The [interior argument](interior.md) gives a positive result for $N\le(1-\delta)M^2$ with fixed $\delta>0$ in the original range. It is also natural to ask how large a shrinking deficit $M-\sqrt N$ must be before this particular approximation fails.

## Reproduction

Run `python3 check_corner.py` with assertions enabled. [Recorded checks](corner-checks.txt) exhaust all operand pairs and all prefix depths on thirteen small targets, testing exact counts, nesting, the field-independent column bound and binary ranks. The test deliberately uses the more aggressive switch $t\ge 8m$ to exercise both cases at small sizes. It also checks the distinct nonempty target count at $n=45$. These tests check algebra and finite inequalities, and cannot establish the asymptotic conclusion on their own.
