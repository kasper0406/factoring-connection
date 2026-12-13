# A square divisor on every anchor

**13 December 2026. Unconditional overlap bounds and finite checks.**
For RSA-1024, let $x=\lfloor\sqrt N\rfloor$ and $R_i=(x+i)^2-N$.
Take any four distinct offsets in $I=[-65536,65536]\cap\mathbb Z$
and **one** outside offset with $65536<|u|\le 2^{80}$. If the
absolute product of these five rows is a square, then the four
anchor rows have square divisors at least as large as the following,
after sorting by decreasing size.

| Input | Largest | Second | Third | Smallest |
|---|---:|---:|---:|---:|
| RSA-280 | $2^{263}$ | $2^{221}$ | $2^{142}$ | $2^{87}$ |
| RSA-1024 | $2^{306}$ | $2^{262}$ | $2^{177}$ | $2^{150}$ |
| RSA-1536 | $2^{495}$ | $2^{428}$ | $2^{296}$ | $2^{243}$ |
| RSA-2048 | $2^{688}$ | $2^{598}$ | $2^{428}$ | $2^{372}$ |

The first three columns extend the [previous estimates](square-divisors.md)
to either sign of the outside offset. The **fourth column** comes
from bounding a gcd separately at each anchor. This part holds for
**any number** of distinct anchors in $I$ if there is just one outside
row. It needs neither minimality nor a successful split of $N$.

## 1. The overlap that can be certified without factoring

Write $W=2^{16}$, $H=2^{80}$ and $B=H+W$. As in the
[private-prime test](private-primes.md#4-what-happens-on-the-rsa-challenge-inputs),
remove from $|R_i|$ all powers of every prime shared with a different
row in $I$. Call the result $C_i=d_i s_i^2$ with $d_i$ squarefree.
We compute $C_i$ by gcds and leave $d_i,s_i$ unknown.

For RSA-1024 we certified the following **without assuming any square
product**. For every $i\in I$ and $1\le |u-i|\le B$,
$$
  2^{150}\gcd(C_i,R_u)\le C_i. \tag{1}
$$
The [complete table](fourth-window.txt) gives the corresponding
exponent $q$ for all 28 [inputs](rsa-open.txt).

In a square product every prime of $d_i$ must occur in $R_u$ because
it occurs in no other anchor. Thus $d_i\mid\gcd(C_i,R_u)$, and
(1) implies $s_i^2=C_i/d_i\ge 2^{150}$. This is a **necessary
condition**. In particular, (1) does not say $d_i>2^{150}$ or
that any of these very large squares exists.

For the other three columns the previous proof only used the outside
row via its absolute size and its divisibility. Since
$0\le N-x^2\le 2x$, both signs satisfy
$$
 |R_u|\le M_\pm=2x(H+1)+H^2.
$$
The [checker](check_fourth.py) verifies that replacing $2xH+H^2$
by $M_\pm$ does not change its ceiling binary logarithm on any of
the 28 inputs. Hence the three [earlier exponents](square-divisor-checks.txt)
still apply. We make no change here to the population estimates.

## 2. How the certificate works

Fix one anchor. Put $C=C_i$, $A=2(x+i)$ and $t=u-i$. We check
$\gcd(A,C)=1$ on every row. Since $C\mid R_i$, the difference of
the two squares gives
$$
 g=\gcd(C,R_u)=\gcd(C,t(t+A))=ef,\quad
 e=\gcd(C,t),\quad f=\gcd(C,t+A).
$$
Indeed $e,f$ are coprime. In particular $e\le |t|\le B$ for the
offsets of interest. The two factors have very different sizes, so
we allow **different orders of vanishing** at $0$ and $-A$.

Choose integers $0\le a\le m$, $m\ge1$, and a nonzero polynomial
$P(t)=\sum_j p_j t^j$ with integer coefficients satisfying
$$
\begin{aligned}
 C^{a-j}&\mid [z^j]P(z) &&(0\le j<a),\\
 C^{m-j}&\mid [z^j]P(z-A) &&(0\le j<m).
\end{aligned} \tag{2}
$$
The first expansion gives $e^a\mid P(t)$, the second $f^m\mid P(t)$.
Multiplying the two divisibilities and using $e\mid t$ yields
$$
 g^m\mid t^{m-a}P(t). \tag{3}
$$
For example, $a=0,m=1$ only needs $P(-A)\equiv0\bmod C$. A short
line $P(t)=r+bt$ with $r\equiv bA\bmod C$ can already suffice.

To certify $2^qg\le C$ simultaneously for all $1\le |t|\le B$, check
$$
 2^{qm} B^{m-a}\sum_j |p_j| B^j\le C^m \tag{4}
$$
and exclude integer roots of $P$ in that range. Indeed the nonzero
multiple in (3) is then at most $(C/2^q)^m$ in absolute value. A
short polynomial alone would leave a gap at its roots.

On RSA-1024 the degree-two search covers 130,749 rows. Allowing
degree five covers another 322. The final two offsets, $-51050$ and
$34738$, use degree seven with $(a,m)=(1,3)$. Their
[actual polynomials](fourth-examples.txt) are small enough to check
directly from $N$ without regenerating the full window.

## 3. Why there can be only a few exceptions

Here is a finite counting bound independent of lattice reduction.
It also explains the choice of degree seven. Let $C>1$,
$\gcd(A,C)=1$, and take $D$ distinct integers $t_j$ in $[1,B]$.
Use $e_j,f_j,g_j$ as above and set
$$
 L=\binom{a+1}{2}+\binom{m+1}{2},\qquad
 \Delta=\prod_{j<k}|t_j-t_k|.
$$
Then
$$
 \left(\prod_j g_j\right)^m
 \ \bigg|\ C^L\,\Delta\left(\prod_j t_j\right)^{m-a}. \tag{5}
$$

**Proof.** At each prime power $p^r\mid C$, $r\ge1$, let $v,w$
count the $t_j$ congruent to $0,-A$ respectively modulo $p^r$.
The classes are disjoint. They contribute at least
$\binom v2+\binom w2$ pairs agreeing at this level. Use the integer
inequality $\binom v2\ge av-\binom{a+1}2$ and its counterpart for
$w,m$. On summing over $r$ for each prime, the valuation of
$C^L\Delta$ is at least that of $\prod_j e_j^a f_j^m$. Multiply by
$(\prod_j t_j)^{m-a}$ to obtain (5). Negative $t_j$ in $[-B,-1]$
are handled separately by reflection, replacing $A$ by $-A$.

For $(a,m,D)=(1,3,8)$ we have $L=7$. If all eight overlaps exceeded
$C/2^{150}$, (5) would imply
$$
 C^{17}<2^{3600}B^{44}.
$$
But every RSA-1024 private part has [at least 420 bits](private-window.txt),
and $2^{3600}(2^{80}+2^{16})^{44}<2^{17\cdot419}$. Hence at most
**seven** exceptional offsets per side per anchor are possible from
the sizes alone. The certificates in §2 reduce this to **zero** for
this input. The distinction matters. For $A=C-1$ and $t=1$ the
overlap is all of $C$ regardless of its size.

There is also a useful uniqueness test if $d$ is fixed. For distinct
$t,v$ with $d\mid C$ and $d\mid t(t+A),v(v+A)$ we have
$d\mid tv(t-v)$. Every prime power in $d$ divides $t$, divides $v$,
or puts both in the class $-A$. Thus $d>B^3$ permits at most one
such offset on a given side. This argument by itself does not locate
the offset when $d$ is unknown.

## 4. Finding the list without factoring $C$

The counting bound has an algorithmic counterpart. This is a
specialisation of small-root lattice methods. See
[Bernstein](https://cr.yp.to/ntheory/smallheight-20080502.pdf),
[Cohn and Heninger](https://arxiv.org/abs/1008.1284), and
[Harvey and Hittmeir, Lemma 2.2 and §2](https://arxiv.org/abs/2202.12401)
for the reduction bound and integer root finding. We make no priority
claim for the interpolation method.

Take $D\ge m+a$. Use one polynomial of each degree $0,\ldots,D-1$,
of the form
$$
 C^{\max(a-j,m-k,0)}t^j(t+A)^k.
$$
Start with $j=k=0$. At each step increase the index with larger
remaining order ($a-j$ or $m-k$), choosing $j$ in a tie. Once both
orders are exhausted keep increasing $j$. Every row satisfies (2).
The positive exponents of $C$ on the leading coefficients run from
$m$ down to $a+1$ once and from $a$ down to 1 twice. They sum to $L$.

For integers $b,S$ with $S>0$, use as lattice rows the coefficient
vectors after the substitution $t=b+Sz$. The basis is triangular
and has determinant $C^L S^{\binom D2}$. LLL with parameter $3/4$
gives a nonzero integer combination $P$ satisfying, for $|t-b|\le S$,
$$
 |P(t)|\le \sqrt D\, 2^{(D-1)/4} C^{L/D} S^{(D-1)/2}. \tag{6}
$$
Indeed LLL bounds the Euclidean norm of the new coefficient vector,
and $|z|\le1$ gives the factor $\sqrt D$. Take the same integer
combination before substitution to obtain $P(t)$ satisfying (2).

For the previous eight-dimensional example, centre one side at
$b=S=B/2$. Then (6) times $2^{450}B^2$ is strictly less than $C^3$.
Raising to power eight reduces this to $2^{3598}B^{44}<C^{17}$.
Consequently **every** exception must be a root of $P$, and we
can find the complete list by integer root finding and direct gcds.
This takes polynomial time in the bit lengths at fixed dimension.
The implementation below instead seeks certificates with no roots
on either side, often in smaller dimensions.

### A general threshold

Fix $0<\beta<1/2$ and $B\le C^\beta$. For any fixed
$$
 \theta>\beta+\sqrt{\beta(1-\beta)}
$$
there are at most a constant number of integers $1\le |t|\le B$
with $\gcd(C,t(t+A))\ge C^\theta$. A list containing them can be
computed in polynomial time given $A,C,B$ with $\gcd(A,C)=1$.
The constant and dimension can depend on $\beta,\theta$.

To see this, the exponent of $C$ in the bound for $g$ from (3) and
(6) with $b=0,S=B$, away from roots, is at most
$$
 \frac{L}{Dm}+\beta\left(1-\frac am+\frac{D-1}{2m}\right)
 +O_{D,m}(1/\log C).
$$
Take $m$ large with $a/m$ close to $\sqrt{\beta/(1-\beta)}$ and
$D/m$ close to $1/\sqrt{\beta(1-\beta)}$. These choices permit
$D\ge a+m$. The first two terms tend to
$\beta+\sqrt{\beta(1-\beta)}$. Fix parameters giving a strict gap
to $\theta$. For sufficiently large $C$ all exceptions are among the
at most $D-1$ integer roots, and bounded $C$ can be handled directly.
The same limiting count follows from (5) one side at a time.

For comparison, imposing equal multiplicities $a=m$ gives the
threshold $\sqrt{2\beta}$ after optimising $D/m$. The improvement
uses $e\le B$ at the known small root zero. No optimality of either
exponent for the underlying arithmetic problem is asserted.

## 5. Reproduction

The [C++ search](check_fourth.cpp) first tries a line by Euclid's
algorithm. It then tries $(a,m,D)=(0,1,3),(1,2,6),(1,3,8)$ with
columns scaled by $H^j$ for the search only. Every acceptance
requires (2), (4) with the full $B$, and a root check. After removing
factors $t,t+A$ outside the test interval, it uses linear division,
a quadratic discriminant or absence of a root modulo a small integer.
An inconclusive root test cannot certify a row.

In [fourth-window.txt](fourth-window.txt) the columns are the RSA
label, exponent $q$ and the counts first certified at the four
stages. We targeted 150 on RSA-1024. For the remaining inputs we
used $\lfloor(b_{\min}-1)/2\rfloor-96$ with $b_{\min}$ the minimum
bit length of $C_i$, to keep most tests linear. These are certified
targets, not maxima.

Run from this directory with GMP, C++17, Python 3.10+ and SymPy.
The following separate run writes temporary shared parts and
polynomials. Each polynomial line gives $i,a,m,p_0,p_1,\ldots$
in ascending order. The optional last directory argument to the
C++ search enables this export.

~~~sh
set -e
work=$(mktemp -d)
mkdir "$work/shared" "$work/polys"
g++ -O3 -std=c++17 check_private_window.cpp -lgmpxx -lgmp -o "$work/window"
g++ -O3 -std=c++17 check_fourth.cpp -lgmpxx -lgmp -o "$work/fourth"
while read -r label n
do
    echo "$label $n" | "$work/window" 65536 --shared > "$work/shared/$label"
done < rsa-open.txt
"$work/fourth" "$work/shared" "$work/polys" < rsa-open.txt > "$work/table"
diff -u fourth-window.txt "$work/table"
awk 'NF == 11' "$work/polys/1024.polys" > "$work/examples"
diff -u fourth-examples.txt "$work/examples"
while read -r label n
do
    python3 check_fourth.py "$label" "$work/shared" "$work/polys"
done < rsa-open.txt
python3 check_fourth.py > "$work/checks"
diff -u fourth-checks.txt "$work/checks"
~~~

We checked all 3,670,044 polynomials independently in Python using
binomial expansions and exact integer roots, including SymPy over
the integers for degrees above two. This check uses the shared-part
files. The [ordinary checks](fourth-checks.txt) independently
reconstruct the two degree-seven examples by direct pairwise gcds
and exercise the divisibilities on small cases with repeated primes.

## 6. The remaining gap

An overlap bound is useful because it turns single-anchor exclusion
into a concrete square-divisor test. For example, a proof that
$s_i<2^{75}$ would now discard that RSA-1024 anchor regardless of
the other choices. Equivalently, each surviving private part must
have a square divisor of size at least $2^{150}$. The [character
screen](square-divisors.md#1-what-can-be-certified-about-the-private-parts)
only proves $d_i>2^{32}$. A uniform $d_i>2^{149}$ would already
exclude every four-anchor completion by the product bound.

The next test is to obtain **upper** bounds on $s_i$ or simultaneous
lower bounds on the $d_i$ for the surviving anchors. Once multiple
outside rows are allowed they can divide the work of cancelling
$d_i$, and (1) alone no longer forces this square size. The result
does not exclude arbitrary four-anchor completions on any named
input, and gives no lower bound for general factoring.
