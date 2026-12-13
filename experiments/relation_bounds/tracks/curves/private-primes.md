# How much can a five-row dependency have in common with another?

**13 December 2026. Proposed unconditional bounds and finite certificates.**
The [previous overlap bound](fifth-completions.md) concerns replacing
one row by one other row. Here we allow the second square product to
share **any nonempty proper subset** of the first five rows. A bound
on prescribed squarefree parts also applies when no second product exists.

For the [28 RSA challenge inputs](rsa-open.txt) we can say more locally.
Every row in the signed window through $65\,536$ has a prime factor
that occurs to odd order in that row and is absent from all the others. The three sets of four
anchors from the [completion tests](completion-checks.txt) admit **no**
positive fifth offset through $2^{80}$ on any input, even allowing
nonminimal products. See [§4](#4-what-happens-on-the-rsa-challenge-inputs)
for the different scopes of the two tests.

## 1. A bound for prescribed squarefree parts

Fix five distinct positive integer offsets $S$. Write
$X\le N<2X$, $B=\sqrt X$, $x=\lfloor\sqrt N\rfloor$,
$R_i=(x+i)^2-N$ and $\operatorname{sf}(r)$ for the positive squarefree
part of $r>0$. Require the five rows to give a square product with no
proper nonempty square subproduct. For a nonempty proper $A\subset S$ set

$$
n_A=\operatorname{sf}\Big(\prod_{i\in A}R_i\Big).
$$

Since $n_A=n_{S\setminus A}$ we can take $|A|=1$ or 2.
For a prescribed positive squarefree $n$, the count with $n_A=n$ is

$$
\ll_S B^{o(1)}
\begin{cases}
(B/n)^{1/2} & |A|=1,\\
B^{2/3}n^{-1/3} & |A|=2 .
\end{cases} \tag{1}
$$

For a list of at most $L$ distinct values the respective bounds are
$B^{o(1)}(BL)^{1/2}$ and $B^{o(1)}(BL)^{2/3}$ by summing in increasing
order. In particular the pair estimate gives a power saving for
$L\le B^{1/2-\epsilon}$. Section 3 extends the range using the earlier
concentration theorem. None of this assumes a curve or a proper gcd.

We use two [fixed-row and quadratic norm facts](moving-fifth.md#2-two-counting-facts).
For a fixed value of any one of the five rows there are $B^{o(1)}$
minimal witnesses. An equation $au^2-bv^2=c$ with $abc\ne0$ and
integer data and unknowns of polynomial size in $B$ has $B^{o(1)}$
solutions, also for signed coefficients. The singleton case of (1)
follows immediately by counting $R_i=n m^2\ll_S B$.

### The two-row case

Let $A=\{i,j\}$, $i<j$. Write
$$
R_i=d a m^2,\qquad R_j=d b t^2,\qquad ab=n,
$$
where $d$ is the gcd of the two squarefree parts. There are
$B^{o(1)}$ choices of $a,b$, since $n\ll_S B^2$ for a witness.
Put $M=\max(a,b)$ and $m_0=\min(a,b)$.

* For $d\le T$ count the values of the row containing $M$. This costs
  $\ll_S B^{o(1)}\sum_{d\le T}\sqrt{B/(dM)}
  \ll_S B^{o(1)}\sqrt{BT/M}$.
* For $d>T$ there are $\ll_S B/(T\sqrt n)$ pairs $(m,t)$.
  Each such pair gives only $B^{o(1)}$ possible $d$, as shown below.

Taking $T=(B/m_0)^{1/3}$ gives
$B^{2/3+o(1)}M^{-1/2}m_0^{-1/6}\le B^{2/3+o(1)}n^{-1/3}$.
The estimates remain valid if $T<1$, when the first range is empty.

For fixed $a,b,m,t$ interpolate the monic quadratic
$R(y)=(x+y)^2-N$ at $i,j$. At each remaining $h$ this gives
$$
R_h=c_h+\frac{d L_h}{j-i},\qquad
c_h=(h-i)(h-j),\qquad
L_h=(j-h)a m^2+(h-i)b t^2 . \tag{2}
$$
The three slopes are nonzero and the three roots in $d$ are distinct.

1. If $L_h=0$ then $R_h=c_h$ and
   $R_iR_jR_h=c_h^2(2x+i+j)^2$, against minimality.
2. If $L_h c_k=L_k c_h$ then $R_h/c_h=R_k/c_k=\lambda$.
   Subtracting $\lambda(y-i)(y-j)$ from $R(y)$ leaves
   $(1-\lambda)(y-h)(y-k)$. Evaluating at the four labels gives
   $R_iR_jR_hR_k=(\lambda(1-\lambda)c_h c_k)^2$.
   An integer which is a rational square is an integer square, again
   violating minimality.

Put $F_h=(j-i)R_h$. The product of $n(j-i)$ and the three $F_h$
is a square. A prime of odd valuation in $F_h$ therefore divides
$n(j-i)$ or one of the nonzero pairwise determinants of the linear
forms (2) after clearing denominators. These integers are fixed for
the pair $(m,t)$ and have polynomial size. There are $B^{o(1)}$
choices of squarefree parts for two of the forms. Eliminate $d$
between them to get the nonzero quadratic norm equation above. Each
solution gives $d$, then $R_i,R_j$, hence at most one $x,N$. This
proves (1), including the cases of opposite signs of the slopes.

## 2. Replacing a block of rows

Suppose a second square product uses $A$ and a nonempty set $T$
of positive offsets outside $S$. It need not be minimal. Then

$$
n_A\mid
\left|\prod_{\{i,j\}\subset S}(i-j)
        \prod_{v\in T}\prod_{i\in S}(v-i)\right|. \tag{3}
$$

Indeed any prime in $n_A$ divides a row in each of $A,S\setminus A,T$.
There are at most two roots of $(x+y)^2=N$ modulo that prime, so
two of those three labels coincide modulo the prime. This also
handles 2. Only squarefree divisibility is used.

Take $T$ of bounded size with labels bounded by a fixed power of $B$.
For a prescribed $T$, (3) gives $B^{o(1)}$ choices for $n_A$.
Thus the count of inputs with this additional product is at most
**$X^{1/3+o(1)}$** for arbitrary proper overlap and **$X^{1/4+o(1)}$**
if only one original row is retained or omitted. A list of $L$ such
sets costs the list bounds in §1 up to $B^{o(1)}$.

### One fixed outside label suffices for the quarter power

If $T=\{v\}$ with $v$ fixed, the upper bound is **$X^{1/4+o(1)}$**
even for two or three shared rows. Here $R_v=n_A w^2\ll_v B$.
Fix one of the $B^{1/2+o(1)}$ possible values $r=R_v$.
The five original rows are now the linear forms
$$
f_i(x)=r+(i-v)(2x+i+v).
$$
A collision of roots requires $r=(i-v)(j-v)$. Away from those
finitely many values the same determinant and norm argument as in
§1 gives $B^{o(1)}$ inputs per $r$.

For each exceptional $r$, collisions form a matching since $i$
determines at most one $j$. Five is odd, so there is an unmatched
form. Its squarefree part divides the product of its four nonzero
determinants with the other forms. This leaves $B^{1/2+o(1)}$
values of that row and hence of $x$ for each exceptional $r$.
The [two-completion family](fifth-completions.md#4-a-sharp-overlap-with-two-different-completions)
shows the quarter power is sharp for the overall one-label assertion.

## 3. What would a large isolated set have to do?

Fix $0<\epsilon<1$. Even a list of $L\le B^{1-\epsilon}$ possible
values of $n_A$ captures only $O_{S,\epsilon}(B^{1-\delta})$ inputs for
some $\delta>0$. For a singleton use (1). For a pair use the
[ten-pair concentration theorem](five-row-concentration.md) with
tolerance $1/24$. Outside its power-saving error, the product of the
six $g_{jk}$ crossing from the pair to the other three is at least
$B^{6(1/4-1/24)}=B^{5/4}$. These six integers are pairwise coprime and
divide $n_A$ jointly. For each $n_A$ there are $B^{o(1)}$ choices
of these six products by divisor counting. Fix $i\in S$. For each
crossing edge $jk$ the [two-row congruence](moving-fifth.md#3-six-internal-edges-recover-the-bucket)
gives
$$
R_i\equiv(j-i)(k-i)\pmod {g_{jk}} .
$$
CRT fixes $R_i$ modulo at least $B^{5/4}$, leaving at most one possible
value for large $B$. Now use the fixed-row bound. This costs
$L B^{o(1)}$ in addition to the power-saving error.

In particular for fixed $m\ge1$, outside a power-saving set there is
**no** second square product touching a nonempty proper part of $S$
and using at most $m$ outside labels up to $B^{(1-\epsilon)/m}$.
Indeed (3) gives a list of size $O_m(B^{1-\epsilon+o(1)})$, so apply
the preceding result with $\epsilon/2$.

This identifies a limitation of trying to produce alternatives.
A hypothetical $B^{1-o(1)}$ set at one prescribed fifth label
would already be isolated in this stronger sense on almost all its
inputs. The bound for short lists of $n_A$ still applies directly
to isolated witnesses. We have no such list covering all of them.
The missing estimate is a saving when the reconstructed rows range
over almost $B$ different squarefree parts. In particular the
[pointwise Fourier target](fifth-prime.md#5-a-sufficient-cancellation-estimate-for-a-power-saving)
remains open.

## 4. What happens on the RSA challenge inputs?

We used the [same 28 integers](rsa-open.txt) as the [earlier audit](rsa-audit.md),
checked against the [published list](https://en.wikipedia.org/wiki/RSA_numbers#Unsolved_RSA_numbers)
on 13 December 2026. The following checks are finite and independent
of the asymptotic arguments. They use no factors of the challenge numbers.

### Every row through 65,536 in both directions

For $I=[-65536,65536]\cap\mathbb Z$ put $r_i=|R_i|$,
$P=\prod_{i\in I}r_i$. Let $C_i$ be what remains of $r_i$ after
removing **all powers** of primes dividing $P/r_i$. Then $C_i$ is
nonsquare precisely when some prime of odd valuation in $r_i$ is
absent from every other row. A single gcd can leave extra powers
of shared primes. To remove them, divide by $g=\gcd(r_i,P/r_i)$
and iterate with the gcd of the current quotient and the previous $g$.

The [window checker](check_private_window.cpp) computes $P\bmod r_i^2$
by a product and remainder tree. Exact division by $r_i$ gives
$(P/r_i)\bmod r_i$, enough for the first gcd. This uses the standard
[remainder-tree technique](https://cr.yp.to/arith/scaledmod-20040820.pdf)
to check the [private-prime criterion](../sieve/README.md) directly.

All **3,670,044** values of $C_i$ are nonsquares. Thus even the
absolute product of any nonempty subset fails to be a square. This
extends the [rank test](rsa-audit.md#a-finite-certificate-for-all-subsets)
by a factor of 16 in radius and explains the failure row by row.
It gives no lower bound on the size of an individual private prime.

### Four arbitrary anchors and one larger row

The [window output](private-window.txt) gives the label, radius,
number of certified rows and minimum bit length $b$ of $C_i$.
Write $C_i=d_i s_i^2$ with $d_i$ squarefree. For **any** four distinct
anchors in $I$ and a positive fifth offset $u\le H$ outside $I$, a
square product forces
$$
\prod_{i\text{ anchored}} d_i\mid R_u,\qquad
\max_{i\text{ anchored}} s_i^8
\ \ge\ \frac{2^{4(b-1)}}{2xH+H^2}.
$$
Indeed the four private parts are pairwise coprime and their odd
valuations can only cancel at the fifth row. Multiply $C_i=d_i s_i^2$
and use $R_u\le2xH+H^2$.

For $H=2^{80}$ this forces at least one anchor residual to have a
square divisor of size at least $2^{2e}$ as follows.

| Input | Minimum bits $b$ | Forced $e$ | Square divisor at least |
|---|---:|---:|---:|
| RSA-280 | 367 | 114 | $2^{228}$ |
| RSA-1024 | 420 | 135 | $2^{270}$ |
| RSA-1536 | 680 | 233 | $2^{466}$ |
| RSA-2048 | 937 | 329 | $2^{658}$ |

This is a necessary condition only. Nonsquareness of $C_i$ says
nothing about how much of it can be a square.

### Three prescribed sets of four anchors

For each input we also tested all $1\le u\le 2^{80}$ outside each
of the following sets, in order.

| Index | Anchors | Earlier examples |
|---:|---|---|
| 0 | $1,2,3,4$ | No parabolic completion in the previous test |
| 1 | $75,80,96,120$ | [Fifth label 150](five-cycle.md) |
| 2 | $195,234,780,2340$ | [Fifth labels 180 and 3380](fifth-completions.md#4-a-sharp-overlap-with-two-different-completions) |

Let $F$ be the product of the four anchor residuals. Each supplied
prime $p$ of odd valuation in $F$ forces $p\mid R_u$. Taking any
anchor $i$ with $p\mid R_i$ gives
$$
u\equiv i\quad\text{or}\quad -2x-i\pmod p.
$$
The [certificate data](anchor-primes.txt) give the RSA label, anchor
index and a subset of these primes, obtained by partial factorisation
of the residuals. The [checker](check_private.py) verifies each prime
by recursively certifying the factorisation of $p-1$ and finding an
element of order $p-1$ modulo $p$. It checks odd valuation directly.
No completeness of the supplied prime lists is required.

CRT gives all candidate progressions. For each positive representative
through the limit, reject a nonsquare residue of $FR_u$ modulo any
auxiliary modulus, then test the survivors by integer square root.
Across 84 tests, 70 have no candidate in range after CRT. The remaining
14 have 4,188,141 candidates in total, with **zero square products**.
For RSA-1024 the counts before the final tests are 29, 0 and 105.
This excludes isolated products for these four-anchor choices too.

### Verification and open cases

Run from this directory with Python 3.10+, SymPy and a C++17 compiler
with GMP and its C++ bindings. The large window is separate from the
Python regression suite.

~~~sh
g++ -O3 -std=c++17 check_private_window.cpp -lgmpxx -lgmp -o /tmp/private-window
/tmp/private-window < rsa-open.txt > /tmp/private-window.txt
diff -u private-window.txt /tmp/private-window.txt
python3 check_private.py > /tmp/private-checks.txt
diff -u private-checks.txt /tmp/private-checks.txt
~~~

An independent check propagated the product outside each subtree
modulo the subtree product, then removed shared powers by a gcd with
a large power of the first gcd. It agreed on all counts and minimum
bit lengths. A second CRT implementation using modular square roots
and the direct CRT formula agreed on all 84 candidate counts and
found no hits.

The [Python output](private-checks.txt) includes $e$, the three CRT
counts and the number of hits. Positive controls recover 150 and
both 180 and 3380 by CRT and by direct enumeration. Small-input checks
enumerate 242 minimal supports, 2,420 pair choices and 705 overlaps
with one or two outside labels. A separate proportional-row control
gives a four-row square, illustrating the minimality restriction in (2).

Windows with several larger offsets, other choices of anchors and
other row generators remain open. The finite exclusions do not select
a unique way in which a larger dependency must arise. Neither they
nor the counting bounds imply a general factoring lower bound.
