# Moving the degree drop gives infinitely many connected five-row cubics

**12 December 2026. Proposed unconditional result.** The
[midpoint finiteness argument](connected-nodes.md) cannot extend to
arbitrary positions of the degree-dropping label. Already its **cross**
incidence type admits infinitely many inequivalent connected patterns
over $\mathbb Q$. In particular their minimality survives discarding
constant square classes in the base variable, with the single unmatched
root allowed. This resolves the connectedness issue in the
[earlier construction](nodal-cubic.md).

For each pattern we give an integral scaling. Any fixed finite menu of
rational gcd tests with one exact affine square root in the sense of
[the earlier note](nodal-cubic.md) misses $\Theta(X^{1/12})$ distinct
inputs in $[X,2X)$ with a minimal unit split. One quadratic radicand
suffices. In any fixed finite rational window containing the five offsets,
at most $O(1+\log W)$ parameters up to $W$ have an extra dependency.
The constants can depend on the pattern, window and menu. There is no
claim about growing windows, general factoring or infinitely many semiprimes.

## 1. A small normalised example

Use a quadratic $Q$ with leading coefficient $A$ and put
$$
X_0=(u-p)Q/2,\quad V=(1-pu)Q-1,\quad M=X_0^2-V,
\qquad R_j=V+2jX_0+j^2 .
$$
The two branches at $Q=0$ meet at $(0,-1)$ through the labels $1,-1$.
The row at $p$ drops to degree two. Take
$$
p=7,\quad Q=(2u^2-9u-3)/20,\quad h=1/6,\qquad
(j)=(1,-1,11/5,-2,13).
$$
The five rows, each divided by its own leading coefficient, are
$$
\begin{aligned}
&(u+1)Q/A,\qquad (u-1)Q/A,\\
&(u+1)(u-5)(u+5/2),\\
&(u-1)(u-5)(u-h),\\
&(u+5/2)(u-11)^2 .
\end{aligned}
$$
Every cut separating a nonempty proper subset crosses a shared simple
root away from $h$. This is the source of minimality.

Take $u=h+6w^2$ and $D=1080$. The bucket and offsets are
$$
\begin{aligned}
N &=D^2 M,\quad x=D(X_0+p)=11664w^6-21384w^4+8505w^2+8380,\\
U &= x^2-N=D^2(1-p^2)(Q-1),\\
i_j&=D(j-p)\in\{-6480,-8640,-5184,-9720,6480\}.
\end{aligned}
$$
Thus the actual rows are $D^2R_j$. The translation by $Dp$ cancels
the cubic term in the remainder. For large positive $w$, $-2x-1<U<0$
by degrees, so $x=\lfloor\sqrt N\rfloor$. At $w=1717$ the
[checker](check_offcentre.py) certifies
$$
89317801309757661917986743333597767551037939449
=298512922196229081843529\cdot299209162044395929938481 .
$$
It checks primality by recursive order tests, all 30 proper nonempty
subsets, the unit condition, both signs and quadratic recovery.
See the [output](offcentre-checks.txt).

## 2. How to vary the example

For $p\ne\pm1$ write $j(r)=(pr+1)/(r+p)$. Then
$$
R_{j(r)}/(j(r)-p)=(u+r)Q+(1-r^2)/(r+p).
$$
Choose the other three labels as $j(a),j(b),j(c)$ with $b=-5/3$.
For their meetings use
$$
m(r,s)=-\frac{prs+r+s+p}{rs+p(r+s)+1},\qquad T=m(a,b),\quad S=m(a,c).
$$
Set $f=(u+1)(u-T)(u-S)$ and
$$
Q=\frac{1-a^2}{a+p}\frac{f(u)/f(-a)-1}{u+a}.
$$
This specifies the three roots of the $a$ row. The $b$ row must also
meet the $-1$ row at 1. Solving this condition gives
$$
v=3a^3-a^2-7a+1,\qquad c=(pv-4)/(4p-v),\qquad h=S-2+a-b .
$$
The monic $b$ row is then $(u-1)(u-T)(u-h)$. For the $c$ row divide
its monic cubic by $u-S$ and demand a double root of the quotient.
One sufficient factor of its discriminant numerator is $G=Lp^2+Bp+K$,
where
$$
\begin{aligned}
L&=9a^4-42a^3+76a^2-78a+51,\\
B&=-27a^5+99a^4-42a^3-254a^2+341a-85,\\
K&=45a^5-126a^4+16a^3+198a^2-181a+64 .
\end{aligned}
$$
The checker verifies these identities symbolically, including divisibility
after clearing denominators. Only the open set where the displayed
operations are defined, the indicated roots stay distinct and the rows
have full degree is used. It contains $(a,p,c)=(3,7,-15)$.

Write $J=(a-1)(a+1)(3a-7)$. Direct expansion gives
$$
B^2-4LK=J^2(a-1)(3a-7)(3a+1)(9a-17).
$$
Consequently $z=128/(a-1)$ and $y=128(2Lp+B)/(J(a-1)^2)$ identify
this open part birationally with
$$
E:\quad y^2=(z-144)(z-96)(z+96).
$$
Recover $a$ from $z$ and then $p$ linearly from $y$. Our point is
$P=(64,640)$. Doubling gives $(160,512)$ and $z(3P)=-704/9$.
By [Nagell–Lutz](https://simonrs.com/eulercircle/rtag2020/heidi-elliptic.pdf#page=12)
this is impossible for a torsion point on this integral model.

Take rational points arbitrarily close to $P$ simultaneously over the
reals and at 17 and 31. One may include any further finite set of primes.
There are infinitely many such points in every neighbourhood. Indeed
the product of the local projective elliptic curves is a compact
topological group, so a subsequence of distinct multiples of $P$
converges. Differences of successive members approach the identity,
with infinitely many distinct differences since none is zero. Add $P$.
Use neighbourhoods small enough to preserve the strict real signs and
the indicated finite reductions. The coordinate $p$ varies infinitely
often since no constant $p$ makes $G$ identically zero in $a$
(the leading term forces $p=5/3$, which fails). Hence $j(b)$ varies
infinitely often relative to $1,-1$. A fixed five-point configuration
has only finitely many ordered normalisations, proving inequivalence.

## 3. Arithmetic on the family

Let $d_0=A\prod_j(j-p)$. The row product has square class $d_0(u-h)$.
Use $u=h+d w^2$ with $d/d_0$ a nonzero rational square. At the example
$d=6$ works. Keep $d>0$, $A>0$ and $p>1$ by real proximity. For a
general member use the [integral scaling argument](nodal-cubic.md#5-derivation-and-infinitely-many-patterns)
with $F=X_0+p$, $J_0=(1-p^2)(Q-1)$ evaluated at $u=h+d_0 y^2$.
Specifically take $y=w/L_0$ and include all primes up to 12, coefficient
and offset denominator primes and numerator primes of the leading
coefficient of $F$ in $L_0$. Use sufficiently high equal exponents and
$v_r(D)=6v_r(L_0)-v_r(\operatorname{lc} F)$ at these primes, zero
elsewhere, with $D>0$. Then $x=DF$, $U=D^2J_0$ and $D(j-p)$ are
integral, $x$ has unit leading coefficient at the selected primes and
all other coefficients of $x$ and all of $U$ vanish there. So $N(1)$
avoids them. Elsewhere the degree-12 root bound applies. In the explicit
example the checker verifies primitivity and avoidance up to 12 directly.

The span of $1,x,U$ equals that of $1,Q,uQ$ since $p^2\ne1$, and
$u$ is recovered as a ratio. At the example
$$
Q(h)/A=-20/9\quad\text{is nonsquare modulo 31},\qquad
M\bmod31\quad\text{is irreducible of degree six}.
$$
Both persist by local proximity. The [node and resultant argument](nodal-cubic.md#2-why-affine-square-roots-fail)
now applies verbatim in $u$. In brief, an affine function taking a new
square root on the double cover would have to be $(u-h)$ times a linear
square divided by $d$. Its equal values on the two branches would force
$Q(h)/A$ square. Other nonsquare tests succeed on at most $O(1+\log W)$
parameters by the even-polynomial argument there. For rational tests
in $w^2$, nonzero resultants and CRT give a positive-density progression
of misses and units, since $N$ is irreducible in $w^2$ with no fixed
prime divisor in $w$. The odd square root of the row product separates
the two sheets over each of the six roots of $M$, giving both proper
sign gcds for large unit inputs by the [sign argument](nodal-cubic.md#3-what-one-quadratic-square-root-buys).
The degree in $w$ gives the count. Conversely with
$$
Q=1+U/(D^2(1-p^2)),\qquad B_1=2(x/D-p)+pQ=uQ,
$$
one gets $w=\pm\sqrt{Q(B_1-hQ)/d}/Q$ and hence both factors.

## 4. Why outside rows cannot add a fixed identity

Use the [split-label test](nodal-cubic.md#4-no-other-fixed-row-dependency)
with prime 17. The checker verifies that $R_p$ is irreducible quadratic
modulo 17 and that $\operatorname{disc}_u(R_j)/(j-j(c))$ has degree
five and no root there. Its leading coefficient is a unit. Thus every
outside full row is squarefree. The degree-dropping row cannot participate
since at $Q=1$ the coordinate $X_0$ determines $u$ and a shared root with
another rational label would be rational.

Every root of a participating outside row, except possibly $h$, needs
an outside mate. The paired roots of the five rows have both slots
occupied, and an even incidence cannot cancel an odd one. Shared roots
are rational since two labels determine $X_0,V$ and hence $u$ off the
node. Only $\pm1$ pass through the node. A split cubic must have label
integral at 17, since otherwise its discriminant divided by $j^6$
reduces to the nonsquare $-27A^2$. A label reducing to $p$ is impossible
by the irreducible quadratic reduction. Thus the leading coefficient
is a unit and all roots are integral there.

Start with every residue giving a split cubic, retaining multiplicities
when testing splitting. At each distinct root $u$ other than the residue
of $h$ require the partner $-2X_0(u)-j$ to remain. Simultaneous pruning
gives **4, 1, 0** candidates. This cannot delete a true outside support,
even when some reductions coincide. Hence only the five rows can occur,
and connectivity forces all five. The even-polynomial bound applied
to the finitely many other subsets gives the asserted exception count.

The [midpoint cases](connected-nodes.md) are still open apart from the
excluded triangle. A separate question is whether any connected
off-centre type besides the cross supports a positive-dimensional family
with these arithmetic properties.
