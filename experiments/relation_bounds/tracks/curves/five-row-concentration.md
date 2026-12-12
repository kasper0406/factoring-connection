# A power saving unless all ten pairs are large

**12 December 2026. Proposed unconditional reduction, for review.**
This addresses the [isolated-value question](rational-coverage.md#checks-and-the-outstanding-gap)
without putting the input on any curve. It narrows the case left by
[page 3](../../relation-bounds.tex). The exponent for the full problem
is still open.

## Statement

Write $B=\sqrt X$, $X\le N<2X$, $x=\lfloor\sqrt N\rfloor$. Choose
five distinct positive offsets from $[1,H]$, $H=B^{o(1)}$, even after
seeing $N$. Label rows by the offsets themselves and put

$$
R_i=(x+i)^2-N,\qquad \Delta=2\prod_{i<j}(j-i).
$$

Suppose their product is a square with no nonempty proper square
subproduct. Call primes not dividing $\Delta$ good. Define $g_{ij}$
as the product of good primes occurring to odd order in both $R_i$
and $R_j$. Empty products are one.

**For every fixed $\epsilon>0$ there is a $\delta>0$ such that at most
$O(B^{1-\delta})$ witnesses fail either of these two requirements.**

1. Every one of the ten $g_{ij}$ lies in
   $[B^{1/4-\epsilon},B^{1/4+\epsilon}]$.
2. The edges $ij$ with no prime factor $\ge B^{1/4-\epsilon}$ form
   a matching. Thus at least eight distinct good primes of that size
   are required, one on each of at least eight different pairs.

Witnesses count the input and the five-element set. This covers useful
splits as a subset. For instance, even **one** missing edge earns a power
saving over $X^{1/2+o(1)}$. In $X$ units the edge scale is $X^{1/8}$.
There is no assertion that the surviving configuration occurs frequently,
or that most actual dependencies have it. They might all be sparse enough
to fit in the error term.

## 1. Removing small rows and large square parts

Fix the offsets. All rows are positive and $\ll BH$. A good prime
dividing two rows divides $2x+i+j$, by subtraction. It cannot divide
a third. Thus the ten edge products are pairwise coprime and

$$
R_i=L_i\prod_{j\ne i}g_{ij},\qquad
L_i=b_i u_i^2,\quad b_i\mid\operatorname{rad}(\Delta).
$$

For each fixed $R_i=r$ there are only $B^{o(1)}$ minimal witnesses.
Indeed the other rows are the linear forms
$f_j(x)=r+(j-i)(2x+i+j)$. Two have a common root only if
$r=(j-i)(k-i)$, in which case $r f_j f_k=r^2(2x+j+k)^2$ contradicts
minimality. Otherwise the squarefree kernel of each $f_j$ divides
$r$ times the product of its nonzero pairwise determinants with the
other three forms. This follows by reducing modulo each prime of odd
valuation. The product has polynomial size, so there are $B^{o(1)}$
choices of two kernels. Eliminating $x$ from two such forms gives
$au^2-bv^2=c$ with $abc\ne0$ and all data and variables polynomially
bounded. The [page 3 norm argument](../../relation-bounds.tex) applies
also to signed coefficients. Multiply by $a$ and count ideals of norm
$|ac|$ in $\mathbb Q(\sqrt{ab})$, then generators up to units.
Imaginary units give bounded multiplicity, real ones cost $O(\log B)$,
and square $ab$ gives ordinary divisor counting. Each solution determines
$x$ and $N$.

Consequently $R_i\le B^{1-\eta}$ or $L_i\ge B^\eta$ for any row costs
$O(B^{1-\eta/2+o(1)})$ witnesses for fixed $0<\eta<1$. For the latter
sum $O(BH/u^2)$ possible row values over $u\ge B^{\eta/2-o(1)}$.

## 2. A criterion at one row

Fix an ordered pair $i,j$. Write $d=g_{ij}$, $M=\prod_{k\ne i,j}g_{ik}$
and $L=L_i$. For a dyadic interval $A\le d<2A$ suppose

$$
A\ge B^{1/5},\quad M\ge B^{1/10},\qquad
M=m_0\cdots m_l,\quad l\le4,\qquad
m_0\le A B^{1/50},\quad m_v\le A B^{-\rho}\ (v>0) . \tag{1}
$$

Here $\rho>0$ is fixed, and any factor may be one. The factors need
not respect edge boundaries. **These witnesses total $O(B^{1-\delta'})$
for some $\delta'(\rho)>0$.**

To see this, freeze $L$ and the three other edge products at row $i$.
The substitution $2x+i+j=dt$ gives

$$
dt\equiv C\pmod M,\qquad C\equiv j-k\pmod {g_{ik}}\quad(k\ne i,j).
$$

Thus $C$ is a unit. The possible pairs lie in $A\le d<2A$,
$1\le t\le T=\lceil 20BH/A\rceil$. Here $T\ge M$ since $R_i=LMd\le
20BH$. Count all pairs in this rectangle satisfying the congruence
and having a nonzero square value of

$$
F(d,t)=\prod_k [LMd+(k-i)(dt+k-j)] .
$$

This enlarges the set, dropping even squarefreeness of $d$. A pair
determines at most one input. We show a saving over $AT/M$.

### Equidistribution in a small auxiliary modulus

For some $\sigma>0$ depending only on $\rho$, uniformly for $(q,M)=1$,
$q\le B^\sigma$, the congruence pairs in any fixed residue class
$(r,s)$ modulo $q$ number

$$
\frac{\varphi(M)}{M}\frac{AT}{Mq^2}
+O\left(\frac{AT}{M} B^{-\sigma}\right). \tag{2}
$$

Use additive orthogonality on $t-C\bar d$ modulo $M$, restricting
$(d,M)=1$. Frequency zero gives the main term by inclusion-exclusion
with error $O((A+T)B^{o(1)}/M)$. For nonzero frequencies $h$ write
$n=M/(h,M)$ and $e_n(z)=\exp(2\pi\mathrm i z/n)$. If $n<B^{1/100}$,
the $t$ sum on its progression is $O(n)$ by a geometric series.
Together these frequencies cost $O(AB^{3/100}/M)$, which saves a power.

For $n\ge B^{1/100}$ the needed estimate, proved below, is

$$
\left|\sum_{\substack{A\le d<2A,\ d\equiv r\bmod q\\(d,M)=1}}
e_n(a\bar d)\right|\ll A B^{-\lambda},\qquad (a,n)=1 . \tag{3}
$$

Here $\lambda>0$ is uniform even for $q\le B^\lambda$, shrinking it
as necessary. The $L^1$ sum over all frequencies of the absolute
$t$ sums is $O(T+M\log M)$ by the geometric series bound since $q$
permutes residues modulo $M$. This proves (2) with smaller $\sigma$.

### Square detection

Take primes $p$ in $[B^\gamma,2B^\gamma]$ avoiding $LM\Delta$, with
$0<\gamma<\sigma/10$. For $d\not\equiv0\bmod p$ the four factors
other than row $i$ have roots in $t$ given by
$-LM/(k-i)-(k-j)/d$. Each pair collides for at most one $d$.
The quadratic character sum over $t$ is $O(\sqrt p)$ away from these
exceptions by Weil. Hence the complete double sum is $O(p^{3/2})$.

For distinct such primes use (2) with $q=pp'$ and the Chinese remainder
theorem. The sum of the product of their two quadratic characters of
$F$ over the congruence pairs is

$$
\ll (AT/M)(q^{-1/2}+q^2B^{-\sigma}).
$$

On a nonzero square the sum of the characters over all selected primes
is their number minus $O_\gamma(1)$ since $|F|$ is polynomially bounded.
Square this sum and add over all congruence pairs. There are
$B^{\gamma+o(1)}$ selected primes by the prime number theorem.
The diagonal terms cost at most $O(AT/M)$ each by $T\ge M$, and the
last display handles the other terms. Dividing by the square of the
prime count gives a power saving over $AT/M$ uniform in the frozen data.

For each $M$ there are $B^{o(1)}$ ordered factorisations into the
three edge products by the divisor bound. To sum over $L$, first
remove $L\ge B^\eta$ by §1. Then
there are at most $B^\eta$ choices of $L$, and summing $1/M$ costs
$O(\log B)$. Take $\eta$ smaller than half the square-detection saving.
Dyadic choices and the offset sets cost $B^{o(1)}$. This proves the counting criterion.

## 3. Proof of the short inverse sum estimate

This uses the arithmetic van der Corput method, as in
[Heath-Brown](https://matwbn.icm.edu.pl/ksiazki/aa/aa47/aa4713.pdf)
and [Irving](https://arxiv.org/abs/1403.8031). We give the details
because the modulus and frequency can have large common factors.

Take $0<\xi<\min(\rho,1/1000)/20$ and initially $q\le B^\xi$.
Remove $(d,M/n)=1$ by inclusion-exclusion over $e\mid M/n$.
Terms $e>B^\xi$ cost $B^{o(1)}(A B^{-\xi}+1)$ in total. For smaller
$e$ write $d=e(qz+r')$ with the appropriate residue $r'$. The $z$
interval has length $D\asymp A/(eq)\gg A B^{-2\xi}$ and the slope
$eq$ is a unit modulo $n$.

Split $n$ by intersecting it with the factors in (1). Retain the
factor from $m_0$ if it is at least $B^{1/500}$, otherwise retain
a largest factor. The retained $n_0$ is at least $B^{1/500}$ since
$n\ge B^{1/100}$ and there are at most five factors. It is at most
$A B^{1/50}$. Every other nontrivial factor $n_v$ is at most
$D B^{-2\xi}$ for large $B$, including a discarded small first factor.
There are $k\le4$ of these. By squarefreeness the summand factors by
CRT into bounded periodic functions, zero at nonunits, with phases
a unit times the reciprocal of the affine variable at each modulus.

For each $n_v$ in turn average translates by $h n_v$,
$1\le h\le J=\lfloor B^\xi\rfloor$. The shifts fit inside a span of
length $D$. To spell out the differencing step, write a current
interval sum as $\sum_z f(z)G(z)1_I(z)$ with $|I|\le D$,
$f$ the periodic factor being removed. Average the translated sum,
pull out the invariant $f(z)$ and use Cauchy–Schwarz over a span
of at most $2D+O(1)$. After expanding the square,

$$
\left|\frac{S}{D}\right|^2
\ll J^{-1}+\frac1J\sum_{h=1}^J
\left|\frac1D\sum_{z\in I\cap(I-hn_v)}
G(z+hn_v)\overline{G(z)}\right|.
$$

Iterate, using Cauchy–Schwarz on the shift averages. The $2^k$-th
power of the original normalised sum is bounded by a constant times
$J^{-1}$ plus the mean absolute final normalised sum.

At each prime $p\mid n_0$ with $p>k$ and $p\nmid h_1\cdots h_k$,
the last phase has a simple pole, even if some shifts collide. Indeed
up to a unit and a possible reversal of signs, its partial-fraction
coefficients are the coefficients of

$$
\prod_{v=1}^k(1-Z^{h_v n_v})\quad
\bmod (Z^p-1)\quad\text{over }\mathbb F_p,
$$

using the variable before applying the fixed affine map. The product
has order exactly $k<p$ at 1. Thus it is nonzero modulo $(Z-1)^p$.
Adding an arbitrary linear Fourier phase preserves a simple pole,
which rules out an Artin–Schreier difference plus a constant. The
[Weil bound for rational functions](https://www.math.ksu.edu/~cochrane/research/stepmix.pdf)
therefore gives $O_k(\sqrt p)$ for each complete twisted sum, omitting
at most $2^k$ excluded arguments. Use $p$ at the remaining primes.

CRT and completion of an interval (the geometric-series $L^1$ estimate
again) bound the final sum divided by $D$ by

$$
B^{o(1)}
\left(\frac1{\sqrt{n_0}}+\frac{\sqrt{n_0}}D\right)
\gcd(n_0,h_1\cdots h_k)^{1/2}.
$$

The gcd factor averages to $B^{o(1)}$ by submultiplicativity and
$J^{-1}\sum_{h\le J}\gcd(n_0,h)^{1/2}\le\sum_{b\mid n_0}b^{-1/2}$.
Both terms in parentheses save a fixed power by the bounds on $n_0,D,A$.
The same completion works directly for $k=0$. Taking at most four
square roots and summing the $B^{o(1)}$ inclusion-exclusion terms
proves (3) for sufficiently small $\lambda>0$.

## 4. Why the surviving weights are forced

Suppose some fixed $\epsilon$ admits no power saving for failures.
Along a sequence there would be at least $B^{1-o(1)}$ such witnesses.
Keep a common offset set and dyadic ranges for all ten edges, losing
only $B^{o(1)}$. Pass to a subsequence so that the normalised edge logs
$\log g_{ij}/\log B$ tend to weights $w_{ij}$. By §1 the sums at all
vertices must be one. Indeed a fixed deficit implies a small row or
a large $L_i$, and a fixed excess is impossible.

At any vertex with largest weight $a<4/5$, the top three weights must
be equal. Otherwise choose a largest edge as $d$, the next as $m_0$
and the last two as $m_1,m_2$. We have $a\ge1/4$ and the remaining
mass is $1-a>1/5$. The strict gap to the third weight gives (1) with
some fixed $\rho>0$, contradicting the size of the retained set.

Edges of weight at least $4/5$ form a matching. Some vertex is
unmatched by oddness. It has three edges of weight at least $1/4$,
none to a matched vertex. This requires at least four unmatched
vertices, so all five are unmatched.

Now let $a$ be the global maximum. Its incident vertices each have at
least three edges of weight $a$, so there are at least four such
vertices. If there are four, the fifth has mass $4(1-3a)=1$, giving
$a=1/4$. If all five are incident and $a>1/4$, each has exactly
three maximum edges, impossible by parity. Thus every weight is $1/4$.

Finally suppose two incident edges both lack a prime of size
$B^{1/4-\epsilon}$, passing to a common pair by pigeonholing.
We may decrease $\epsilon$ to below $1/10$. Each edge product splits
into two factors of size at most $B^{1/4-\epsilon/4}$. Indeed multiply
its primes until first reaching $B^{\epsilon/3}$. The overshoot is
bounded by the largest prime and the complementary factor is at most
$B^{1/4-\epsilon/3+o(1)}$. At this vertex use the other two edges for
$d,m_0$ and the four smaller factors for the rest of (1). This is
again a power saving, proving both claims.

## What remains

At the balanced scale one can face $d$ of length $B^{1/4+o(1)}$
against $M$ of size $B^{3/4+o(1)}$ with **three** prime factors near
$B^{1/4}$. No long average of shifts by one such factor is guaranteed.
The next target is cancellation averaged over the three moduli and
their prescribed CRT residues, or a constraint using another row
simultaneously. The argument does not bound general factoring time.

[Checker](check_concentration.py) · [Output](concentration-checks.txt).
The controls enumerate small minimal products and regular weightings,
test the pole calculation including collisions, and compare grouped
Fourier contributions against direct product congruences. These are
finite checks of steps in the proof, not a numerical test of the
asymptotic exponent.
