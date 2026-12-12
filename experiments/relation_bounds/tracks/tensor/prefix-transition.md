# The prefix-first transition near the largest product

**12 December 2026. Unconditional.** For the [fixed operand cut](README.md#model-and-statement), the cheap [corner approximation](corner-approximation.md) extends far beyond a constant number of blocks. Curvature first matters when the product of the two operand deficits can carry into the high half of the product. Counting those carries gives matching upper and lower bounds until their number reaches the block size.

Take $M=2^n$, $n\ge45$, $m=2^{2\lfloor(n-18)/9\rfloor}$ and an odd target $M^2/4\le N<M^2$. Set

$$
 H=M-\sqrt N,\quad S=\left\lceil(M^2-N)/M\right\rceil,\quad K=S^2/M .
$$

Thus $H\le S\le2H+1$. Read all $2n$ bits of $de$ from the high end. At depth $r$ the table $A_r$ tests $P\le de<P+W$, where $W=M^2/2^r$ and $P=W\lfloor N/W\rfloor$. Write $d=x+u,e=y+v$ in $[0,M)$ with $m\mid x,y$ and $0\le u,v<m$. Rows are $(u,v)$ and columns $(x,y)$. As before, one may impose $1<d<e$ and $d^2<N$ at all stages.

* There are nested binary approximants $A_{r+1}\le B_r\le A_r$ (take $B_{2n}=A_{2n}$) of peak rank $O(1+K)$ over any field, with relative Frobenius error at most $\epsilon_*=\sqrt{128m/\sqrt M}=2^{-5n/36+O(1)}$.
* For $S\le M/(4m)$, arbitrary complex approximants with relative Frobenius error at most $1/32$ have peak rank $\Omega(\min(1+K,m))$. The obstruction for large $K$ occurs at $r=n$.

In particular for $K\le m$ and $\epsilon_*\le\epsilon\le1/32$ the optimal peak is $\Theta(1+H^2/M)$ in the stated near-corner range. The error interval is nonempty for all sufficiently large $n$. At $H=O(\sqrt M)$ even exponentially vanishing error permits bounded peak rank. At $H=M^{1/2+\delta}$ for fixed $0<\delta<1/9$ the peak grows as $\Theta(M^{2\delta})$ (equivalently, take $H$ within constant factors of this scale). These are bounds on full stage tables for this one schedule. The [exact obstruction](README.md) still applies without error.

## Upper bound by diagonal intervals

Put $a=M-d$, $b=M-e$, $s=a+b$. The identity $de=M^2-Ms+ab$ decomposes a threshold $de\ge C$, $0\le C\le M^2$, as follows. Let $L=(M^2-C)/M$. All $s\le L$ pass. A passing pair has $a,b\le L$ since $de\le Md,Me$. Thus the remaining ones satisfy

$$
 L<s\le L+L^2/M,\qquad a(s-a)\ge M(s-L).
$$

For each such integer $s$ the second condition cuts out a single interval of $a$, possibly empty.

The bulk $s\le L$ has at most three nonzero column masks. Indeed $s=2M-x-y-u-v$, so the threshold on $u+v$ moves by multiples of $m$, giving at most two partial masks and the full mask. At fixed $s$, equality fixes $u+v$ to one of at most two values across all columns. The interval condition on $a=M-x-u$ has at most three nonzero masks on $u$ since only its endpoint blocks can be partial. Hence each extra diagonal costs at most six in rank. The fixed operand restrictions multiply these counts by at most eight by the [block geometry argument](corner-approximation.md#block-geometry). Summing disjoint pieces gives rank at most $8(3+6\lceil L^2/M\rceil)$ for the threshold, also in positive characteristic.

Let $t=W/M$. For $t<\max(4S,\sqrt M)$ take the exact difference of the two thresholds. Both have $L\le S+t\le5S+\sqrt M$, proving the required rank bound. In particular at $W=M$ the exact rank is already $O(1+K)$.

Otherwise $N\ge M^2-Mt/4$, so the band ends at $M^2$ and the next prefix keeps its upper half. Keep only the columns with $xy\ge P$, using their fixed operand masks. This has rank at most eight and retains the next table since $de-xy<2Mm\le Mt/2$. As in the [earlier construction](corner-approximation.md#approximation-and-nesting), at most $2t/m$ boundary blocks lose entries. The $t^2/64$ points with $t/4\le a<t/2$, $t/16\le b<t/8$ still pass, including $d^2\le M^2-7Mt/16<N$. Here $t$ is a power of two at least $\sqrt M\ge 16m$. The squared relative error is at most $128m/t\le\epsilon_*^2$. This proves nesting and the peak bound.

## Lower bound by separating carries

Assume $4\sqrt M\le S\le M/(4m)$. At $W=M$ the product strip is equivalent to

$$
 s=S+c,\qquad c=\lfloor ab/M\rfloor .
$$

Every one has $1\le a,b\le S$. For each $a$ the possible $e$ lie in a half-open interval of length $M/(M-a)<2$, so the total mass $T=\|A_n\|_F^2$ is at most $2S$.

For each integer $0\le c\le K/16$, the number of ones with this carry is between $M/(4S)$ and $6M/S$. To see this, on $0\le b\le S/4$ consider $f(b)=b(S+c-b)$. Its derivative lies between $S/2$ and $2S$ and $f(S/4)\ge3S^2/16>(c+1)M$ since $K\ge16$. The preimage of $[cM,(c+1)M)$ has length between $M/(2S)$ and $2M/S$. Its positive integers satisfy $b>c$ (use $f(c)=cS$ for $c>0$), giving $3S/4\le a=S+c-b<S$ and $a>b$. They pass the optional restrictions because $H\le S/(1+\sqrt{1-S/M})<3S/4$. Rounding leaves at least $M/(4S)$ such points. Reflection across $a=b$ covers all remaining possibilities by concavity, proving the upper bound too.

A row determines $c\bmod m$ since $s\equiv-u-v\pmod m$. Within one column the values of $ab$ at ones differ by at most $2Sm<M$, so the carries are equal or consecutive. Keep all rows of even carry residue and all columns meeting an even carry $0\le c\le K/16$. In each retained column only that carry can now occur. After permutation this submatrix $F$ is block diagonal, grouped by the even residue modulo $m$. It has

$$
 \|F\|_F^2\ge (K/32)M/(4S)=S/128,\qquad
 \|F\|_{\mathrm{op}}^2\le 6(1+K/(16m))M/S .
$$

The latter bound uses the maximum squared Frobenius norm of one block. The restricted approximant has squared error at most $T/1024\le S/512$. Projecting $F$ onto its column space (that of the restricted approximant) therefore captures at least $3S/512$ squared mass, and at most its rank times $\|F\|_{\mathrm{op}}^2$. This yields $\Omega(\min(K,m))$. When $S<4\sqrt M$ the initial table is nonempty, giving the required constant instead.

## Nonempty examples and limits

For a power of two $8\le D\le M/4$ choose odd $a\in[3D/4,D)$ and odd $b\in[D/4,D/2)$. The ordered witness for $N=(M-a)(M-b)$ has $D/2\le H<D$ by the arithmetic-geometric mean inequality. There are at least

$$
 D^2/(64(1+D^2/M))
$$

distinct targets. Indeed the $D^2/64$ choices have multiplicity at most $1+D^2/M$ since $ab\equiv N\pmod M$, and $ab$ determines $s$ and hence the ordered roots. This also exposes the witnesses by enumerating the possible carries and solving quadratics. At $D$ comparable to $\sqrt M$ this gives $\Omega(M)$ odd composite targets. No primality of the operands is assumed.

Beyond $K=m$, carry residues repeat. Can a narrower prefix separate witnesses sharing the same residue and raise the robust peak above $m$? The proof here addresses neither arbitrary two-ended orders nor scalar evaluation or general factoring complexity. It uses no tensor preprint.

[Standard-library checker](check_prefix_transition.py) · [Recorded output](prefix-transition-checks.txt). Run `python3 check_prefix_transition.py` with assertions enabled. Scaled examples check the decomposition exhaustively and larger examples enumerate the half-product strip independently by division. The constants in the asymptotic statement follow from the proof.
