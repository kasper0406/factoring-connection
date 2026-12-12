# A logarithmic saving for all minimal five-row products

**12 December 2026. Proposed unconditional bound, for review.** This includes
isolated square values and the balanced case left open by the
[concentration argument](five-row-concentration.md). The improvement is
logarithmic. A fixed reduction in the exponent of $X$ remains open.

## Statement

Put $B=\sqrt X$, $Z=\log B$. Fix $a>0$ and let $5\le H\le Z^a$.
For $X\le N<2X$, put $x=\lfloor\sqrt N\rfloor$ and take five distinct
positive offsets $i\le H$. Require that the five positive integers
$R_i=(x+i)^2-N$ have square product and no nonempty proper subproduct
is square. For **each** set of offsets the number of inputs is at most

$$
BH\, Z^{-4+o(1)} . \tag{1}
$$

The estimate is uniform for fixed $a$. Thus counting all input and
support pairs costs at most $BH^6 Z^{-4+o(1)}$. In particular the count
is $o(\sqrt X)$ even with offsets chosen after seeing the input when
$H\le(\log X)^c$ for fixed $c<2/3$. For fixed offsets it is at most
$\sqrt X/(\log X)^{4-o(1)}$. No gcd or parametrisation hypothesis is
needed. The [baseline on page 3](../../relation-bounds.tex) still
applies to a wider range of offsets and lengths.

The idea is to find **one row with four nearly equal large primes**.
Once the row and its shared factors are fixed, the other four rows
give a quartic square test on a short arithmetic progression.
Gallagher's larger sieve makes the cost of the unfixed square part
summable up to logarithmic factors in $Z$.

## 1. Concentration to within powers of the logarithm

Use the notation of [§1 of the previous proof](five-row-concentration.md#1-removing-small-rows-and-large-square-parts).
Write $\Delta=2\prod_{i<j}(j-i)$. Outside primes dividing $\Delta$,
a prime occurring to odd order in a row must do so in exactly one
other row. Write $g_{ij}$ for the product shared by $i,j$ in this
sense, $G_i=\prod_{j\ne i}g_{ij}$, and

$$
R_i=L_iG_i,\qquad L_i=b_i u_i^2,\qquad b_i\mid\operatorname{rad}(\Delta).
$$

For any fixed $K>0$, outside $O(B Z^{-K})$ witnesses per support,
there is a constant $C=C(a,K)$ such that

* $L_i\le Z^C$ for every row,
* $B^{1/4} Z^{-C}\le g_{ij}\le B^{1/4} Z^C$ on all ten edges,
* there is a vertex $i$ where **each** of its four edges has a
  prime divisor at least $B^{1/4} Z^{-C}$.

We detail the quantitative changes. Simply substituting a shrinking
$\epsilon$ in the earlier theorem would not justify these assertions.

### Divisor losses on average

Put $Y=20BH$ and freeze $R_i=r\le Y$. The other rows are

$$
f_j(x)=r+(j-i)(2x+i+j).
$$

Set $c_{jk}=(j-i)(k-i)$ for $j,k\ne i$. Values $r=c_{jk}$ are
excluded by minimality since $r f_j f_k=r^2(2x+j+k)^2$.
The pair determinants are $\pm2(j-k)(r-c_{jk})$. Define

$$
V_i(r)=\tau(\Delta)\tau(r)\prod_{j<k,\ j,k\ne i}\tau(|r-c_{jk}|),
$$

omitting the excluded slices throughout. The number of witnesses at
$r$ is $\ll Z V_i(r)^{O(1)}$. Indeed each of two squarefree kernels
divides $r$ times the three corresponding absolute determinants. After
choosing the kernels, eliminating $x$ gives $av^2-bw^2=c$ with $a,b$
a slope times a kernel and $c$ a determinant. The norm argument in the
[previous proof](five-row-concentration.md) costs $O(Z\tau(|ac|))$
by ideal factorisation and unit spacing, including the split case.
Submultiplicativity gives the claim.

Every fixed positive integral moment of $V_i$ sums to $O(Y Z^{O(1)})$.
Use Hölder on the shifted factors, $\tau(\Delta)=Z^{o(1)}$, and
$\tau(n)^s\le\tau_{2^s}(n)$ with $\tau_d$ the ordered $d$-fold divisor
function. The last inequality follows prime by prime by encoding $s$
exponents in $[0,e]$ by the counts of their nested level sets among
the $2^s$ subsets, with counts summing to $e$. Summing $\tau_d$ uses
$d-1$ harmonic sums.

It follows by taking a sufficiently large fixed $P$ that we can discard

$$
r<B Z^{-P},\qquad L_i>Z^P,\qquad \tau(r)>Z^P
$$

for any row at total cost $O(B Z^{-K})$. For the middle condition
$u_i>Z^{(P-O_a(1))/2}$, so at most $O(Y Z^{-(P-O_a(1))/2})$ row
values have such a square divisor. Apply Cauchy–Schwarz with the
second moment of the witness bound. The first condition is similar,
and the last uses a further factor $\tau(r)/Z^P$.

### A logarithmic version of the short inverse sum argument

We may first restrict every edge to $[B^{0.24}, B^{0.26}]$ by the
[power saving already proved](five-row-concentration.md). In the
notation of its §§2–3 take $d=g_{ij}\in[A,2A)$, $M=G_i/d$ and $L=L_i$.
We claim that the witnesses with

$$
M=m_0\cdots m_l,\quad l\le4,\qquad
m_0\le A B^{1/50},\qquad m_v\le A Z^{-R}\quad(v>0) \tag{2}
$$

cost $O(BZ^{-K})$ for sufficiently large fixed $R$. We specify the
losses to keep the order of choices clear.

* Freeze $L$ and the other three edges at $i$. Use the same rectangle
  $A\le d<2A$, $1\le t\le T=\lceil Y/A\rceil$, with $2x+i+j=dt$ and
  $dt\equiv j-k\bmod g_{ik}$ for $k\ne i,j$. Here $M\le T$,
  $M\ge B^{0.72}$ and $\tau(M)\le Z^P$. To save $Z^{-S}$ over $AT/M$
  for any prescribed $S>0$, take auxiliary primes of size $Z^g$,
  $g>S+3$. Avoiding $LM\Delta$ removes only $O_a(Z)$ primes.
* For $q$ a product of two such distinct primes, the residue-class
  estimate (2) in the previous proof holds with error
  $O((AT/M) Z^{-E})$ for any prescribed $E>4g+S+5$ if $R$ is large
  enough. In the Fourier proof, zero and orders $n<B^{1/100}$ still
  have power-saving errors. The sum of absolute progression Fourier
  coefficients is $O(TZ)$, so it suffices to save $Z^{-E-2}$ over
  $A$ in the inverse sums of order $n\ge B^{1/100}$.
* In the inclusion-exclusion there, truncate $e\mid M/n$ at $Z^F$
  with $F>P+E+5$. Larger divisors cost $O(Z^P(A Z^{-F}+1))$. For the
  others the new interval length is $D\gg A Z^{-F-2g-1}$.
  Take $J=\lfloor Z^U\rfloor$ with $U>16(P+E+5)$, then
  $R>U+F+2g+5$. The retained factor $n_0$ is between $B^{1/500}$
  and $AB^{1/50}$ as before. Every other period times $J$ fits inside
  $D$, including a discarded first factor below $B^{1/500}$.
  After at most four differencings the completed term still saves
  a fixed power of $B$ since
  $B^{o(1)}(n_0^{-1/2}+\sqrt{n_0}/D)$ does. The diagonal contributes
  at most $O(J^{-1/16})$ after taking roots. Even summing over $Z^P$
  divisors gives the required saving.
* The same square detector on the five-row product now has relative
  cost $O(Z^{-g+o(1)}+Z^{4g-E})$, including the diagonal. Summing
  $AT/M\ll BH/M$ over dyadic $A$, $L\le Z^P$ and ordered triples of
  other edge products costs $O(BH Z^{P+4})$ by three harmonic sums.
  Thus choose $S>K+a+P+6$ before choosing $g,E,F,U,R$.

This proves the claim without any uniformity assumption on constants
from a fixed-power statement.

### Stability of the five-vertex argument

Write $z_{ij}=\log(g_{ij}/B^{1/4})/\log Z$. All five row sums are
bounded in absolute value by a fixed constant from the bounds on $r,L$.
At each row the largest and third largest $z$ differ by at most $R+2$.
Otherwise take the largest edge for $d$, the second for $m_0$, and the
two smallest for the remaining factors in (2). Thus, outside the errors
already counted, we may rescale the $z$ by a common fixed constant to
make the row sums at most one in absolute value and the gaps at most one.

The rescaled maximum $m$ is at most 4. Indeed if $m>4$, the endpoints
of a maximum edge each have three edges of weight at least $m-1$.
At least four vertices therefore each have three edges of weight at
least $m-2$. If the fifth vertex has no incident edge that large, its
four incident weights are each at most $1-3(m-2)$ by the other rows,
contradicting its row sum. Thus all five have at least three weights
at least $m-3>1$, and none can have four. A 3-regular graph on five
vertices is impossible. The lower bound $-13$ follows from the row
sums and the upper bound. Undo the rescaling to obtain
$B^{1/4}Z^{-C_0}\le g_{ij}\le B^{1/4} Z^{C_0}$ for fixed $C_0$.

If two incident edges both lack a prime at least $B^{1/4}Z^{-C}$,
split each into two factors at most $B^{1/4}Z^{-R-C_0-3}$.
For instance multiply primes until first reaching $Z^{R+2C_0+4}$
and use $C>2R+3C_0+10$ to control overshoot. Use the other two
edges for $d,m_0$. This gives (2) again. The deficient edges form
a matching and therefore miss at least one vertex, proving the claim
of §1 after increasing $C$ if needed.

## 2. Simultaneous test on the remaining four rows

Fix such a vertex $i$ and write $r=L G$ with $G=G_i$, $L=L_i$.
For fixed labelled edge products the congruences
$2x+i+j\equiv0\bmod g_{ij}$ specify a single residue $x_0\bmod G$
by CRT. Write $x=x_0+Gt$. The possible integers $t$ lie in an interval
of length at most $W=2+2B/G$. They must satisfy

$$
r\prod_{j\ne i}f_j(x_0+Gt)=\square .
$$

Set $D_i(r)=\Delta r\prod_{j<k,\ j,k\ne i}(r-c_{jk})\ne0$ and
$\mathcal E(m)=\exp(\sum_{p\mid m}\log(p)/p)$ for nonzero $m$.
We claim that the number of these $t$ is

$$
\ll \sqrt W\,\mathcal E(D_i(r)). \tag{3}
$$

For $p\nmid D_i(r)$ the quartic has four distinct roots modulo $p$
since $G\mid r$. The quadratic-character Weil bound allows at most
$\nu(p)=p/2+O(\sqrt p)$ residue classes including the zeros.
[Gallagher's larger sieve, Theorem 2 here](https://www.math.tugraz.at/~elsholtz/WWW/papers/papers16actamathhungarica.pdf#page=2)
bounds the count by $O(Q)$ when
$\sum_{p\le Q,\ p\nmid D_i(r)} \log(p)/\nu(p)-\log W\ge1$.
Indeed, for $m$ surviving integers the number of ordered distinct
pairs equal modulo $p$ is at least $m^2/\nu(p)-m$. Sum with weight
$\log p$ and bound each pair by the log of its absolute difference.
By $\sum_{p\le Q}\log(p)/p=\log Q+O(1)$ and convergence of
$\sum_p\log(p)/p^{3/2}$ the denominator is at least

$$
2\log Q-2\log\mathcal E(D_i(r))-\log W-O(1).
$$

Choose $Q$ a sufficiently large constant times the right side of (3).
This is where using the other rows jointly saves a square root of the
progression length.

## 3. Averaging the bad-prime loss and counting the primes

Write $g_{ij}=p_j h_j$ on this vertex with $p_j$ in the band
$[B^{1/4}Z^{-C},B^{1/4}Z^C]$ and $h_j\le Z^{2C}$. Put
$h=\prod h_j$, $k=Lh$, $n=\prod p_j$, so $r=kn$ and $G=hn$.
Fix $L$ and the four $h_j$. In a dyadic block $V\le n<2V$,
$V=B^{1+o(1)}$, the number of candidate $n$ is

$$
\ll V Z^{-4+o(1)}.
$$

In fact, after choosing three primes the fourth has
$O(V/(Zp_1p_2p_3))$ possibilities by the prime number bound whenever
the interval meets the band. The sum of reciprocals of primes in the
band is $O_C(\log Z/Z)$ by dyadic subdivision. Permuting labels costs
at most $4!$ per $n$.

For every fixed integer $s>1$, uniformly for the polylogarithmic $k$,

$$
\sum_{\substack{V\le n<2V\\D_i(kn)\ne0}}
\mathcal E(D_i(kn))^s\ll_s V Z^{o(1)} . \tag{4}
$$

Primes dividing $k\Delta$ cost $Z^{o(1)}$ by splitting at $\log Z$
and using $k\Delta\le Z^{O(1)}$. Those above $Z$ cost $O_s(1)$ since
$\log|D_i(kn)|=O(Z)$. For the remaining primes expand the product
with weights $a_p=\exp(s\log(p)/p)-1\ll_s\log(p)/p$.
The polynomial $D_i(kn)$ has at most seven roots modulo each such
prime. Thus each squarefree divisor $d$ in the expansion occurs at
most $7^{\omega(d)}(V/d+1)$ times. The part with $V/d$ costs $O_s(V)$
by convergence of $\prod_p(1+7a_p/p)$. The rest costs at most
$\prod_{p\le Z}(1+7a_p)=Z^{O_s(1)}$, negligible here. This proves (4).

By Hölder the weighted count on candidate $n$ is at most
$V Z^{-4+4/s+o(1)}$. Since $s$ can be arbitrarily large and fixed,
we write this as $V Z^{-4+o(1)}$. Multiply by the bound
$O(1+\sqrt{B/(hV)})$ for $\sqrt W$ in (3). Summing the resulting
geometric series over blocks up to $Y/(Lh)$ costs

$$
Z^{-4+o(1)}
\left(\frac{Y}{Lh}+\frac{\sqrt{BY}}{h\sqrt L}\right).
$$

The four sums of $1/h_j$ cost $O((1+\log Z)^4)$, and
$\sum_{L\le Z^C,\ L=b u^2,\ b\mid\operatorname{rad}(\Delta)}L^{-1/2}
\ll\tau(\Delta)(1+\log Z)=Z^{o(1)}$.
With $Y=20BH$ and $K>5$ in §1 this proves (1).

## Checks and next obstruction

[Exact checks](check_five_sieve.py) · [Output](five-sieve-checks.txt).
The tests enumerate small approximate weightings, check quartic
residue counts and the coincident-factor identity, and verify the
integer pair-difference inequality on repeated slices. They do not
establish an asymptotic saving numerically.

The four logarithms come from primality in four short multiplicative
bands. The argument still allows almost every such prime tuple to
generate a candidate. For a power saving, one concrete target is to
control a **second** row's large primes after the first four are fixed.
At that stage the remaining progression can have length one, where
(3) cannot improve the count. No running-time bound for general
factoring follows.
