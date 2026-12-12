# A two-ended lower bound when the target approaches the corner

**Proposed unconditional bound, 12 December 2026.** Use the [same fixed table cut and schedule](README.md), including the optional operand restrictions if desired. Set

$$
H=M-\sqrt N,\qquad L=H^2/M,\qquad
J=2^{\left\lfloor\log_2\min\{m^{1/16},(L/\sqrt m)^{1/4}\}\right\rfloor}.
$$

Assume $J\ge n^4$ and $n$ sufficiently large. Every complete two-ended order has a stage $A$ where $\|Z-A\|_F\le\epsilon\|A\|_F$ implies

$$
\operatorname{rank}_{\mathbb C}Z
\gg \left(1-\epsilon^2-O(J^{-1/2})\right)\sqrt J .
$$

In particular every fixed $\epsilon<1$ costs exponential peak rank for $H\ge M^{5/9+\delta}$ with fixed $\delta>0$. This extends the *range* of the [interior result](interior.md), which gives a stronger exponent away from the corner. The [prefix-only bounds](prefix-transition.md) locate a different threshold at scale $\sqrt M$. The gap between those powers for interleaved orders is open. The bound concerns a representation of all boundary values, with no conclusion about scalar evaluation or general factoring.

## Frontier and strategy

Write $t=W/M$, $q=2^k$ for the prefix width in operand units and suffix modulus. Let $B$ be the largest power of two at most $\min(m,L)/J$. Stop at the first $t=B$ or $q=mJ$. This must occur because the sum of those two bit depths is $\log_2(MmJ/B)<2n$. We have

$$
t\ge B\ge \sqrt m\,J^3/2,\qquad q\le mJ,\qquad H\ge\sqrt M.
$$

As in the [interior proof](interior.md#move-the-frontier), write $T$ for total ones and $R,C$ for the maximum row and column sums. We may delete whole rows costing $\tau T$ ones. Projection on the retained rows gives rank at least $(1-\epsilon^2-\tau)T/(RC)$ with $R,C$ computed after deletion. We show $\tau=O(1/\sqrt J)$ and $RC/T=O(1/\sqrt J)$.

### Wide bands

If $t\ge H$ we must have $q=mJ$. Every survivor has both deficits $a=M-d,b=M-e$ at most $2H+t\le3t$. The band contains a rectangle of side $\gg t$ meeting the optional constraints. For $t\ge4H$ the band ends at $M^2$, so use $t/4<a<t/2$, $t/16<b<t/8$. For $H\le t<4H$ use $d$ just below $\sqrt N$ by $H/100$, with $e$ near $N/d$ on the side having product room at least $W/2$. A displacement of $H/1000$ in that direction leaves room for a square of side $H/10000$ around this point, since $\sqrt N\ge M/2$ and both product derivatives are at most $M$.

Thus $T\gg t^2/q$ by counting unit inverse pairs modulo $q$ in full residue squares. Each row has at most $O(t/m)$ choices of $d$, each determining $e$ modulo $q$, so $R\ll t^2/(mq)$. The [interval inverse estimate](interior.md#bounding-a-column) gives $C\ll m^2/q$ since $\sqrt q\,n^2=o(m^2/q)$. Hence $RC/T\ll 1/J$.

In the rest of the proof $t<H$. Then $d,e\ge M/4$ from the prefix and $a,b\le3H$. For a lower bound take $d$ below $\sqrt N$ by between $H/100$ and $2H/100$. From $N/d$ one may move $e$ an interval of length $t/1000$ in the direction with more room while preserving all restrictions.

### Long arcs, $H\ge M^{4/5}$

For either $Q=q$ or $Q=\max(q,m)$ the count per pair of residues before the suffix is $\asymp Ht/Q^2$. To see this, reuse the [residue-grid argument](interior.md#uniform-area-count-on-a-residue-grid) on the shorter $d$ ranges of length comparable to $H$ just described. It gives the same absolute Fourier error $O(\sqrt{M/t})$ for $t\ll Q$ because the exponential-sum bound holds on subintervals. This is $o(Ht/Q^2)$ even at $t=B$, using $B\ge m/(2J)$ in this regime and $J\le m^{1/16}$. Larger widths follow by rounding. As before this gives $T\gg Ht/q$ and $R\ll Ht/(m\max(m,q))$.

For $q=mJ$ the full-column bound above suffices. For $t=B$ tile the column strip by $O(m/B)$ boxes of side $B$, using bounded derivative of $P/d$. When $q>B$ the inverse estimate gives $C\ll (m/B)(B^2/q+\sqrt q\,n^2)\ll mB/q$ since $B\asymp m/J$. For $q\le B$ count directly for each $d$. In both frontier cases $RC/T\ll 1/J$.

## Short arcs, $H<M^{4/5}$

The product is almost constant along a short diagonal. Use $s=a+b$ and count solutions of

$$
a(s-a)\equiv N\pmod q .
$$

Over any interval of $m$ consecutive $a$ and any interval of $\asymp t$ consecutive $s$, the count is $\asymp mt/q$. At $q=mJ$, imposing $D\mid a-b$ with $D=2^{\lfloor(\log_2 J)/2\rfloor}$ gives at most $O(mt/(qD))$.

Here are details of this uniform estimate. Only units $a$ occur for $q>1$, with $s=a+Na^{-1}\bmod q$. At the suffix frontier the extra restriction becomes $a^2=N\bmod D$, at most four residue classes of $a$ modulo $D$. Take $D=1$ for the ordinary count. For an $a$ interval of length $\le q$, expand the interval indicators for $a,s$ in additive characters, first treating an $s$ interval of length at most $q$. The zero $s$ frequency contributes the interval length divided by $q$ times the exact count of eligible $a$. For nonzero $s$ frequency $v$ and $a$ frequency $u$, one extra residue class adds an average of phases with first coefficient $u+v+jq/D$ and inverse coefficient $vN$. The [complete sum bound](interior.md#bounding-a-column) is $O(\sqrt{q\gcd(v,q)})$ uniformly in $j$. Summing the absolute normalised interval coefficients gives $O(\sqrt q(1+\log q)^2)$ error, using the dyadic gcd sum there. Full periods in $s$ are exact. When $m>q$ repeat over $m/q$ periods of $a$. The error is negligible even relative to $mt/(qD)$ at $q=mJ$ since $t\ge\sqrt m J^3/2$ and $J\ge n^4$. At $q\le m$ with $D=1$ use $t\gg\sqrt q\,n^2$ with diverging ratio. The modulus one case is direct.

For $a$ in a single length-$m$ block, the two product endpoints give functions $s=2M-d-V/d$ for $V=P,P+W$. Their variation is $O(mH/M)=o(B)$ since $|1-V/d^2|\ll H/M$ on the feasible range (extending the range by one block is harmless). Thus the allowed $s$ lie in a common outer interval of length $O(t)$ and, for full blocks inside the lower strip, contain a common inner interval of length $\gg t$. The inner interval can be based on $V=N$ and the one-sided room described above. There are $O(H/m)$ blocks and $\gg H/m$ inside the lower strip. Consequently

$$
T\gg Ht/q,\qquad C\ll m\min(t,m)/q.
$$

For $t>m$ the column bound uses the $O(m)$ possible sums in one column and the same interval estimate at length $m\ge B$. On the suffix frontier delete all rows with $D\mid a-b$ (a row property since $D\mid m$). Applying the extra restriction to each outer interval gives $\tau\ll1/D$.

### Row bound by slicing on the sum

The possible sums $s$ occupy an interval of length $O(t+L)$ since $Ms=M^2-de+ab$. A fixed row specifies $s$ modulo $m$. For each sum, the allowed real $a$ form at most two intervals. Their total length summed over this progression is

$$
O\left(Ht/m+\min(H,\sqrt{Mt})\right).
$$

Indeed $de=(M-s/2)^2-(a-s/2)^2$. Write $z=(M-s/2)^2-P$. For $0\le z\le 2Mt$ the length is $O(\min(H,\sqrt{Mt}))$, and there are $O(1+t/m)$ such sums because $M-s/2\asymp M$. For $z>2Mt$ the length is $O(Mt/\sqrt z)$ and also $O(\min(H,\sqrt{Mt}))$. The first such term fits the latter bound, and the rest sum to $O(Ht/m)$ by spacing $\gg Mm$ in $z$ and the upper limit $z=O(H^2)$ for any survivor in this case.

At the prefix frontier count $a$ modulo $m$. At the suffix frontier two allowed values at the same $s$ differ by a multiple of $m$, and their product difference factors as $(a-a')(s-a-a')$. The second factor has valuation below $\log_2 D$ on retained rows. Hence $a$ is fixed modulo $q/D$. With $U=m$ in the first case and $U=q/D$ in the second, we have

$$
R\ll \frac{Ht/m+\min(H,\sqrt{Mt})}{U}+1+(L+t)/m.
$$

The rounding terms contribute $O(m/H+H/M)$ to $RC/T$ since $m\min(t,m)(1+(L+t)/m)/(Ht)\le 2m/H+H/M$. The length term on the prefix frontier contributes $O(B/m+\sqrt{B/L})$. On the suffix frontier it contributes $O(D/J)$ using the cap $H$. This proves the claimed bound, including either choice at the joint threshold.

## Limits and checks

[Finite checker](check_shrinking.py) · [Recorded output](shrinking-checks.txt)

The checker exercises the sum slicing, row deletion and lifting rules on scaled tables. It does not test limiting constants. The $\sqrt m$ barrier in $L$ comes from the additive-character error for a short interval of sums. A next test is to separate the mass at sums with large $2$-adic discriminant valuation from the ordinary sums when $L\ll\sqrt m$.
