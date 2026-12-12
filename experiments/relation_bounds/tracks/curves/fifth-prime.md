# A fifth logarithm from a prime shared by two other rows

**Proposed unconditional bound, for review.** This uses one extra
divisibility condition even when the first row's congruences leave a
single candidate. The count of the relaxed configurations has a matching
lower bound. It is still open whether the actual square products admit a
power saving.

## Result

Let $B=\sqrt X$, $Z=\log B$, $5\le H\le Z^a$ for fixed $a>0$. For
$X\le N<2X$, $x=\lfloor\sqrt N\rfloor$ and five distinct fixed positive
offsets at most $H$, count inputs for which the product of the five
$R_s=(x+s)^2-N$ is a square with no nonempty proper square subproduct.
The proposed upper bound per support is

$$
BH Z^{-5+o(1)}.
$$

Thus the count over **all** choices of five offsets up to $H$ is
$\le BH^6 Z^{-5+o(1)}$. This is $o(\sqrt X)$ for
$H\le(\log X)^c$ with fixed $c<5/6$, improving the previous $2/3$
range. No curve or gcd hypothesis enters.

## 1. Two congruences, only one of which we count

Use [quantitative concentration](five-row-sieve.md#1-concentration-to-within-powers-of-the-logarithm)
with $K>6$. Outside $O(BZ^{-K})$ witnesses, choose a row $i$ whose
four shared squarefree factors each have a prime $p_s$ in
$\mathcal I=[B^{1/4} Z^{-C},B^{1/4} Z^C]$, one for each $s\ne i$.
As in that proof write

$$
g_{is}=h_s p_s,\quad h=\prod h_s,\quad P=\prod p_s,\quad
r=R_i=LhP=kP.
$$

Here $L=b u^2$, $b\mid\operatorname{rad}(\Delta)$,
$\Delta=2\prod_{j<l}(l-j)$, and $L,h_s,k$ are bounded by fixed powers
of $Z$. Crucially, the proof there shows that the edges **without**
such a prime form a matching. Of the six pairs away from $i$, at least
four therefore have a prime in the same band. Choose one such pair
$j,l$ and prime $q$. All five primes are distinct and avoid $\Delta$.

For $c=(j-i)(l-i)$ we have the exact equivalence

$$
q\mid R_j,\ q\mid R_l
\quad\Longleftrightarrow\quad
kP\equiv c\pmod q,\qquad 2x+j+l\equiv0\pmod q. \tag{1}
$$

Indeed $R_j-R_l=(j-l)(2x+j+l)$ and
$R_j=r+(j-i)(2x+i+j)$. The first congruence alone is a restriction on
the four large primes even before we reconstruct $x$. There are only
boundedly many choices of $i,j,l$.

## 2. Distribution of four prime products

Fix the small factors $L,h_s$ and dyadic intervals inside $\mathcal I$
for the four $p_s$ and $q\asymp Q$. For this upper bound allow the four
$p_s$ to repeat. Write $\alpha_m,\beta_n$ for multiplicities of ordered
products from the first two and last two intervals. These weights are
at most two by unique factorisation. They are supported up to
$M_1,M_2=B^{1/2+o(1)}$ respectively. In this box let $T_q$ count
ordered quadruples with $kP\equiv c\bmod q$. For large $B$ we have
$q\nmid kc$. Put

$$
A_q=\sum_{q\nmid m}\alpha_m,\qquad D_q=\sum_{q\nmid n}\beta_n.
$$

Then

$$
\sum_{q\ \mathrm{prime\ in\ box}}
\left|T_q-\frac{A_qD_q}{q-1}\right|\le B^{3/4+o(1)}. \tag{2}
$$

To see this, expand the congruence by multiplicative characters. The
principal character gives precisely the displayed main term, including
the exclusion of $q$ from the four factors. All other characters modulo
the prime $q$ are primitive. By Cauchy–Schwarz and the
[Bombieri–Davenport multiplicative large sieve, Theorem 2](https://www.renyi.hu/~gharcos/large_sieve.pdf),
the error sum is at most a constant times

$$
\frac1Q
\left((Q^2+M_1)\sum_m|\alpha_m|^2\right)^{1/2}
\left((Q^2+M_2)\sum_n|\beta_n|^2\right)^{1/2}.
$$

Since $\sum|\alpha_m|^2\le2\sum\alpha_m\le 4 M_1$ and likewise for
$\beta$, and $Q=B^{1/4+o(1)}$, this proves (2). The bound is uniform
in the nonzero class $c/k$, even allowing the class to vary with $q$.

In a block $V\le P<2V$, $V=B^{1+o(1)}$, take all intersecting dyadic
boxes and forget the block restriction within each. The product of
their four prime size parameters is $O(V)$ per box. The prime number
bound gives $O(V/Z^4)$ ordered quadruples per box and
$\sum_{q\ \mathrm{in\ box}}1/(q-1)\ll 1/Z$. There are only
$O_C((1+\log Z)^5)$ boxes. Thus (2) bounds the number of candidate
$P$ with at least one such $q$ by

$$
V Z^{-5+o(1)}. \tag{3}
$$

## 3. Returning to inputs

For each $P$ there are at most $4!$ assignments of the primes. We
only need to count actual assignments, where the $g_{is}$ are coprime
in pairs. Apply the [quartic progression estimate](five-row-sieve.md#2-simultaneous-test-on-the-remaining-four-rows)
to these, retaining the square condition. For fixed $L,h_s$ the cost
per assignment is

$$
\ll (1+\sqrt{B/(hV)})\,\mathcal E(D_i(kP)),
$$

with the bad-prime weight defined there. The excluded values
$r=(j-i)(l-i)$ cannot occur by minimality. By
[the moment bound (4)](five-row-sieve.md#3-averaging-the-bad-prime-loss-and-counting-the-primes)
the sum of the $s$-th powers of the weights over **all integers** in
the block is $\ll_s V Z^{o(1)}$ for any fixed integer $s>1$. Applying
Hölder to the set in (3) gives $V Z^{-5+5/s+o(1)}$ for the sum of
weights, hence $V Z^{-5+o(1)}$ as $s$ is arbitrary. No independence
of the weights and the congruences is required.

Summing the geometric series in $V$ up to $Y/(Lh)$ with $Y=20BH$
now costs

$$
Z^{-5+o(1)}\left(\frac{Y}{Lh}+\frac{\sqrt{BY}}{h\sqrt L}\right).
$$

The harmonic sums over the four $h_s$ and the sum of $1/\sqrt L$
over the allowed $b u^2$ cost $Z^{o(1)}$ in total, as in the
[four-logarithm proof](five-row-sieve.md). This proves the claimed bound.

## 4. A sharp obstruction for the projection

Use offsets $1,2,3,4,5$, $i=1$, $j=2$, $l=3$, $k=1$.
Set $D=B^{1/4}$ and take the four labelled primes in disjoint
intervals $[vD/20,(v+1)D/20)$ for $v=10,11,12,13$ in order.
Take $D\le q<2D$ prime. Impose only $q\mid P-2$ on the fifth prime.
From (2) and the prime number theorem the number of these quintuples is

$$
\sim \left(\frac{D}{20\log D}\right)^4\frac{\log 2}{\log D}.
$$

Indeed the intervals are disjoint from the $q$ interval, and partial
summation gives the last factor. The error $B^{3/4+o(1)}$ is negligible.

Each such tuple has a unique integer $x\in[B+2,B+2+P)$ satisfying
$2x+1+s\equiv0\bmod p_s$ for all $s=2,3,4,5$ by CRT. Set
$N=(x+1)^2-P$. As $P\le0.7^4 B$, for large $B$ we have
$X\le N<2X$ and $\lfloor\sqrt N\rfloor=x$. Moreover
$R_1=P$ and $\gcd(P,R_s)=p_s$, since no other prime of $P$
can divide $R_s$. The input determines $x,P$ and all four labelled
primes, and only $O(1)$ primes $q\ge D$ can divide $P-2$.
Thus **even with the bucket and the first four gcds enforced**,
this relaxation admits $\asymp B/(\log B)^5$ distinct inputs.

We have not imposed $q\mid 2x+5$, any remaining edges, or the
square product. This lower bound says nothing about the frequency
of actual dependencies. It shows why just improving the error in
(2) cannot save a power of $X$.

## 5. A sufficient cancellation estimate for a power saving

Here is a precise way to keep the missing congruence. Return to the
[power-scale concentration proof](five-row-concentration.md) and fix
a small $0<\eta<1/100$. Take its tolerance $\eta/10$, also excluding
$L>B^{\eta/10}$ by its §1. Then $k\le B^\eta$ and all five primes
lie in $[B^{1/4-\eta},B^{1/4+\eta}]$. It suffices to work with fixed
offsets here. For a tuple satisfying $kP\equiv c\bmod q$ define the
least nonnegative $y_0\bmod P$ by

$$
y_0\equiv(j+l-i-s)\bar q\pmod{p_s}\qquad(s\ne i).
$$

If the second congruence in (1) holds, $y=(2x+j+l)/q$ is a positive
integer with these residues. Hence for large $B$,

$$
0<y/P\le 4B^{-1/4+5\eta},\qquad y=y_0 .
$$

This also means each tuple and $k$ give at most one possible input,
without enumerating $h_s,L$ separately.

For fixed $k$ let $S_k(t)$ sum $\exp(2\pi\mathrm i t y_0/P)$ over
ordered distinct prime tuples in the widened band satisfying the
first congruence only. With $J=\lfloor B^{7\eta}\rfloor$, a sufficient
**unproved** target is

$$
\frac1J\sum_{k\le B^\eta}\sum_{1\le t<J}|S_k(t)|
\ll B^{1-\eta}. \tag{4}
$$

Indeed the Fejér kernel $J^{-1}|\sum_{v=0}^{J-1}e^{2\pi\mathrm i v z}|^2$
is $\gg J$ throughout the required interval since $7\eta+5\eta<1/4$.
Its Fourier coefficients have absolute value at most one. After
division by $J$ the zero frequency costs at most
$O(B^{1+5\eta}/J)$ by counting four primes as integers and using
$q\mid kP-c$ to leave only boundedly many $q$. The nonzero terms
are controlled by (4). Together with the discarded power-saving
exceptions this would prove $O(X^{1/2-\delta})$ for some $\delta>0$.
This reduction makes no assumption that the residues behave randomly.

[Exact controls](check_fifth_prime.py) · [Output](fifth-prime-checks.txt).
The checker compares direct counts with multiplicative residue histograms
and verifies the Cauchy bound by exact variances, including overlapping
prime intervals. In the disjoint boxes it reconstructs the inputs and
tests both congruences against the actual gcd. These are checks of the
reduction, not asymptotic evidence for (4).
