# Tangencies give an explicit bound for connected cubics

**12 December 2026. Proposed unconditional result in the polynomial model.**
The [previous interpolation argument](offset-bounds.md) needed three
fully paired rows on a cubic. Connectivity lets us use just one. In fact
one such row is forced. The main idea is to keep the double root as a
linear factor after taking a square root on each row line. Values can
then be passed between lines without knowing the double root.

## Statement

Use $x=\lfloor\sqrt N\rfloor>0$, $B=2x$, $S=-2x$, $U=x^2-N$,
$\alpha=U/S$, and $H=\max(2,\max_{i\in I}|i|)$ for at least five
distinct integer labels. Put $L=2H$. Assume the bucket point lies on
a birational polynomial image $(S(t),U(t))$ over $\mathbb Q$ of degrees
$3,\le 3$. Write $r=[t^3]U/[t^3]S$ for the degree-dropping label.
Require the product of the selected $R_i=U-iS+i^2$ in $\mathbb Q[t]$
to be a nonzero constant times a square, possibly times one linear
factor. Join two labels at each parameter over $\overline{\mathbb Q}$
where both orders are odd. Assume this multigraph is connected.

With $\delta_Q=\min_{1\le q\le Q,\ p\in\mathbb Z}|\alpha-p/q|$, we have
$$
B\delta_Q^3 \le 2^{16}H^7,\qquad
Q=6^{32}L^{160}.
$$
One may always use any smaller proven upper bound for
$\operatorname{den}(r)$, including 1 when $r$ is integral.
The general exponent is intentionally loose. The advance over
[fixed-degree rigidity](fixed-degree-recovery.md) is explicit control
by elementary equations in a single variable. For some types the
smaller bounds in section 4 are necessary to beat direct enumeration.

No square specialisation, minimality or proper split is needed for this
exclusion. Conversely an isolated numerical square, or even numerical
minimality, does not imply the polynomial identity and connectivity.
See the [literature comparison](prior-art.md) for the geometric precedent.

## 1. The rows that connectivity supplies

Each parameter involves at most two labels. Each odd incidence is paired
except for at most one, since a root of odd product order has exactly
one odd incidence. Count a triple root once. A cubic has one or three
odd incidences. At most one selected row drops degree, to one or two
since birationality rules out a constant. For the proof call a cubic
with three paired odd incidences an **anchor** and one with a single
odd incidence, paired, a **leaf**. An anchor meets three partners counting
multiplicity. A leaf has a remaining double factor which can be at the
same root. A cubic containing the unmatched incidence is neither.

For $n$ labels let $t$ count cubics with three odd incidences, $u$ count
unmatched incidences and $e$ count odd incidences of the drop row, if
present. If there are $m$ cubics, then
$$
m+2t+e-u\ge 2(n-1)
$$
by connectivity. At least $t-u$ anchors remain. Without a drop, $m=n$,
$e=0$, so there is an anchor. With a linear drop $m=n-1,e=1$ the same
bound holds. With a quadratic drop $m=n-1,e=2$, there is again an anchor
since $t-u\ge\lceil(n-3-u)/2\rceil$.
The quadratic drop has two simple roots by connectivity.

Set aside the linear drop until section 3. If there is only one anchor,
there are at least three leaves. Indeed $m-1-u\ge3$ except possibly
for $n=5$ with a quadratic drop, when parity gives $u=0$.
Some leaf misses the anchor since three attached leaves would exhaust
its degree and isolate this component. Leaves never meet each other
by an odd edge since they have graph degree one. Here and below a
**miss** means absence of an odd edge. An even contact is allowed.

## 2. A polynomial for the drop slope

Consider first the case without a selected drop. Let $F$ be the monic
implicit equation, so $F=(U-rS)^3+G$ with $\deg G\le2$. On the line
$U_i=iS-i^2$ put $y=S-i$. As in
[the restriction formula](offset-bounds.md#1-a-denominator-bound-from-two-rows),
$$
F(S,U_i)=P_i(y)Y_i(y)^2,\qquad w_i^2=(i-r)^3 .
$$
For an anchor, $P_i=\prod_j(y-j)$ over the three partners and $Y_i=w_i$.
For a leaf with partner $j$, $P_i=y-j$ and $Y_i=w_i(y-h_i)$ for an
unknown $h_i$. This includes a triple root. On a miss between two such
vertices the two line restrictions give
$$
P_i(k)Y_i(k)^2=P_k(i)Y_k(i)^2.
$$
Both $P$ values are nonzero. We can pass from $Y_i(k)$ to $Y_k(i)$
by multiplication by a signed square root of $P_i(k)/P_k(i)$.
This works even if the two $Y$ values vanish. At a leaf the change
between two evaluations is simply the difference of the arguments
times $w_i$.

Choose a walk of misses with anchor endpoints and leaf interiors.

* Two anchors missing each other already give $Q=4H$ by the previous
  ratio bound. Otherwise all anchors are mutually adjacent. Four
  such anchors would exhaust their degrees and be isolated.
* With three anchors, some leaf exists since at least four cubics
  avoid the unmatched incidence. It misses at least two anchors.
  Use the length-two walk between them.
* With two anchors there are at least two leaves. Use a length-two
  walk if one misses both anchors. Otherwise go from an anchor to
  one leaf, then a different leaf, then an anchor that it misses.
  The endpoints may coincide.
* With one anchor $a$ choose a leaf $e$ missing it and two other
  leaves $c,d$. Use $a,e,c,d,e,a$.

For a walk $i_0,\ldots,i_n$ of length $n=2,3,5$ set
$A_j=P_{i_j}(i_{j+1})$, $D_j=P_{i_{j+1}}(i_j)$ for $0\le j<n$.
Write $\Delta_0=\Delta_n=1$ and
$\Delta_j=i_{j+1}-i_{j-1}$ otherwise. Passing the values along the
walk and clearing the square roots of all $D_j$ gives a signed sum
of square roots equal to zero at $R=r$, with radicands
$$
Z_j(R)=\Delta_j^2
\left(\prod_{h<j}D_h\right)\left(\prod_{h\ge j}A_h\right)(i_j-R)^3 .
$$
Indeed the initial value is multiplied by all transfers and each
increment by just the subsequent transfers. The final value moves
to the other side. The products only use edge indices $0,\ldots,n-1$.

Multiply the sums over all $2^n$ choices of signs fixing the first sign.
The result is invariant under every individual sign change, including
the first by simultaneous negation, so is an integer polynomial in $R$.
It is **not identically zero**. In each listed walk some interior label
occurs exactly once with distinct neighbours. Around this label its
term has a nonzero half-integral power $3/2$, while every other term
has an ordinary power series. Equivalently, a small complex loop changes
the sign of that term alone. This rules out an identity for each factor,
including for the walk which repeats $e$.

The coefficient multiplying $(i_j-R)^3$ has magnitude at most $L^{n+2}$.
An endpoint uses one cubic and $n-1$ linear factors. Interior terms use
$n$ linear factors and the squared increment. On $|R|=1$ each square
root has magnitude at most $L^{(n+5)/2}$. The circle bound on coefficients
and the rational root theorem give
$$
\operatorname{den}(r)\le (n+1)^{2^n}L^{(n+5)2^{n-1}} .
$$
The polynomial degree is at most $3\cdot 2^{n-1}$, at worst 48.
A drop on the support already has denominator one.

## 3. Control of the bucket without knowing the tangent roots

First assume $B\ge L^2$ and no linear drop. Set
$A=\max(H,|r|)$ and $W=(2A)^{3/2}$. We can choose three rows among
anchors and leaves so each leaf has a known argument $k$ of magnitude
at most $H$ with $|Y_i(k)|\le 2WL^2$. With three anchors no leaves
are needed. With two anchors each leaf misses at least one, so one
transfer gives a bound $WL^{3/2}$. With a single anchor use a leaf
missing it and one more leaf. Moving to the next argument costs at most
$LW$, then the transfer between leaves costs a factor at most $\sqrt L$.

For a chosen leaf $Y_i(S-i)=w_i S+E_i$ with $|E_i|\le3WL^2$.
Hence the difference of $F(S,U_i)$ from $(i-r)^3S^3$ has magnitude
at most
$$
W^2\left(LB^2+2B(6L^2B+9L^4)\right)\le31 W^2 L^2B^2 .
$$
For an anchor the same bound follows by expanding its three factors.
Replacing $(i-r)^3 S^3$ by $((i-r)S-i^2)^3$ costs at most
$27A^2B^2H^2$. Thus $|G(S,U_i)|\le40W^2 L^2B^2$.
Interpolate $G$ at those three ordinates. Each weight is bounded by
$(4H)^2$ as in [the earlier proof](offset-bounds.md#2-interpolation-gives-two-different-bounds).
It follows that
$$
B|\alpha-r|^3\le61440 A^3 H^4 .
$$
For $|r|\le H$ this proves the claim. Otherwise $|\alpha-r|\ge |r|/2$
and $\delta_Q\le1/2$ suffice. For $B<L^2$ the conclusion is immediate.

**Selected linear drop.** Translate to $T=U-rS+r^2$, $S'=S-2r$.
Now $S'$ is a cubic in the linear parameter $T$, and relative labels
$v=i-r$ have magnitude at most $L$. For an anchor $v$ with partners $j$
in relative labels,
$$
S'=v+T/v+C\prod_j(T-vj).
$$
Connectivity supplies an edge $u,w$ away from the anchor since it has
only three edges. At $T=uw$ the left side is $u+w$. The difference
$u+w-v-uw/v=-(u-v)(w-v)/v$ has magnitude at least $1/L$.
Thus $|C|\ge1/(8L^7)$. If $B\delta_1^3>2^{16}H^7$, then
$B\ge L^2$, $|T|\ge B\delta_1/2\ge 2L^2$ and
$|S'-v-T/v|\le3LB$. This forces $B^2\delta_1^3\le1536L^8$,
contradicting the assumption since $H\ge2$.

## 4. Smaller denominators in the five-row nodal cases

Use the [incidence names](connected-nodes.md#1-five-incidence-types)
without requiring a midpoint. Translate the two node labels to $0,b$
by subtracting the first label $a$ from all labels including the drop
slope. Write $r$ for the translated slope in this section only. Its
denominator is unchanged. The other labels are $k,l,m$ and all
differences are bounded by $L$. In the bucket test always use the
original $\alpha$ and the original $H$.

The cross and triangle have three anchors including two which miss
each other, so [the earlier bound](offset-bounds.md) applies.
The remaining three types give the following simpler estimates.

**Fork and tail.** Write $s=S-2a-b$, $v=U-aS+a^2$ in terms of the
original coordinates. The node is now $(0,0)$ and the implicit equation
is $(v-rs)^3=Q(s,v)$ with $Q$ homogeneous quadratic. The row at $k$
is $v=ks-D$, $D=k(k-b)$. Put $z=(ks-v)/D$. If the partners of $k$
are $J$, homogenising its restriction from $z=1$ gives
$$
(v-rs)^3-zQ(s,v)=(k-r)^3\prod_{j\in J}(s-(k+j-b)z).
$$

In the **tail**, $J=(0,b,l)$ and the extra pair $l,m$ supplies
$(s,v)=(l+m-b,lm)$. Here $1-z=(k-l)(k-m)/D\ne0$. Substitution gives
$$
\left(\frac{v-rs}{k-r}\right)^3
=\frac{l^2m(b-l)^2(b-m)}{(-k)(b-k)(k-l)}.
$$
The reduced ratio $u/w$ thus satisfies $|u|\le L^2$, $|w|\le L$.
If $u-ws\ne0$, solving for $r$ gives denominator at most $3L^2$
since $|s|\le2L$ (write $s=l+(m-b)$).
If $u=ws$ then $v=ks$ and $z=0$, so the ratio test alone is vacuous.
The point is distinct from the node, so $s\ne0$. Taking the coefficient
of $z$ with $v=ks-Dz$ gives
$$
Q(s,ks)=s^2(k-r)^2\left((k-r)(3k+l-2b)-3D\right).
$$
The extra point on the cubic therefore forces
$(k-r)(3k-b-m)=3D$. This gives denominator at most $5L\le3L^2$.
Thus $Q_{\rm tail}=3L^2$ throughout.

In the **fork**, $J=(0,l,m)$. For $i=l,m$ substitute
$v=is-i(i-b)$ into $(v-rs)^3-Q$ and divide by $s-i-k+b$.
The quotient has zero discriminant since the remaining root is double.
Multiply this discriminant by
$-k^4(b-k)^2/(i^2(b-i)^2(k-r)^2)$ to obtain $T_i$.
The checker expands
$$
(T_l-T_m)/(r^2(b-k)(l-m)).
$$
It is quadratic in $r$ with nonzero constant term up to sign $6k^2lm$.
The coefficients of $r^2,r$ are integral forms of degrees two and three
with sums of absolute coefficients at most 32. Since $r$ avoids every
selected label, all divisions are valid. Thus the rational root theorem
gives $Q_{\rm fork}=32L^3$, even if the leading coefficient vanishes.

**Chain.** The node rows have remaining partners $k,m$ respectively.
The leaf $l$ meets $k$ and misses both node rows. Use the walk $0,l,b$.
After clearing factors put
$$
X=r^3(l-b)^2(l-k)(b-k),\quad Y=(b-r)^3 l^2(l-m)k,\quad
Z=b^2(l-r)^3 k(b-k).
$$
Then $G=((X+Y-Z)^2-4XY)/l^2$ vanishes. It is an integer polynomial
in the labels and $r$. Its two highest coefficients $A=[r^6]G$ and
$C=[r^5]G$ have degrees six and seven and coefficient sums in absolute
value at most 88 and 204 respectively. They cannot both vanish.
Indeed their resultant in $m$ is
$$
-144 b^4 k^5 l^2 (b-k)^4 (b-l)^4 (k-l)((b-l)^2+k(2b-l)).
$$
Thus simultaneous vanishing forces $k=-(b-l)^2/(2b-l)$, with nonzero
denominator. Substituting into $A=0$ and discarding $m=l$ gives
$$
m=-\frac{12b^4-12b^3l+4b^2l^2-2bl^3+l^4}{l^2(2b-l)}.
$$
But $C$ then equals
$-24b^4(b-l)^4(3b^2-3bl+l^2)^2/(l^2(2b-l)^3)$, nonzero over
the rationals. This gives $Q_{\rm chain}=204L^7$.

## 5. Checks and limits

Run `python3 check_tangent_cubics.py`. The [script](check_tangent_cubics.py)
checks five-vertex graph records, the signed products (including the
actual off-centre seed on the length-two walk), and the algebraic
identities of section 4. The longer formal walks test polynomial
construction only. They are not existence claims. The graph count
includes combinatorial records which may be unrealizable.

The [output](tangent-checks.txt) uses the [same dated list](rsa-open.txt)
and determinant-one rational brackets as the [previous audit](offset-bounds.md).
Entries are exponents $h$ certifying $H>2^h$ from section 3 alone.

| Input | Connected, integral drop | Tail | Fork | Chain |
|---|---:|---:|---:|---:|
| RSA-1024 | 70 | 25 | 17 | 8 |
| RSA-1536 | 106 | 38 | 28 | 13 |
| RSA-2048 | 143 | 52 | 38 | 18 |

These columns are separate sufficient conditions. Keep the strongest
applicable test, including the independent [direct rank check](rsa-audit.md)
through $2^{12}$. In particular the RSA-1024 chain entry adds nothing
to that check. The worst-case walk estimate is far too large to infer
such a finite improvement across all connected types.

A remaining obstruction is a disconnected graph with a pair of leaves
meeting only each other. Numerical minimality cannot be substituted
for connectivity, as the [two negative components](nodal-cubic.md)
demonstrate. Another target is to reduce the degree-48 polynomial
for a single anchor by imposing the unused incidences.
