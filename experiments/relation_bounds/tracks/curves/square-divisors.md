# Three large square divisors would have to occur together

**13 December 2026. Proposed unconditional estimates and finite checks.**
Let $x=\lfloor\sqrt N\rfloor$, $R_i=(x+i)^2-N$, $r_i=|R_i|$.
Take any four distinct anchors in $I=[-W,W]\cap\mathbb Z$ with
$W=2^{16}$ and a fifth row $W<u\le H=2^{80}$. We allow the choices
to depend on $N$. Throughout, a square **absolute** product suffices.
No assumption about minimality, curves or a useful gcd is needed.

The [first test](private-primes.md#four-arbitrary-anchors-and-one-larger-row)
required one very large square divisor. In fact three **different**
anchors would need large square divisors. Each entry below is an
exponent $e$ meaning a square divisor of size at least $2^e$.
The three new thresholds apply simultaneously.

| Input | Previous largest | Largest | Second largest | Third largest |
|---|---:|---:|---:|---:|
| RSA-280 | 228 | 263 | 221 | 142 |
| RSA-1024 | 270 | 306 | 262 | 177 |
| RSA-1536 | 466 | 495 | 428 | 296 |
| RSA-2048 | 658 | 688 | 598 | 428 |

These are necessary conditions. We have neither found these divisors
nor excluded them on the individual inputs. The
[complete table](square-divisor-checks.txt) also gives two different
population bounds. For example, among all 1024-bit integers,

* at most a fraction $2^{-259}$ have the **two-row square divisibility**
  established below as necessary for RSA-1024,
* at most a fraction $2^{-48}$ admit **any** such completion, even
  with completely different shared primes.

Both fractions count subsets of the entire bit interval. The first
event can occur without a completion, and other inputs can have
completions without the first event. Neither fraction assigns a
probability to a named challenge number.

## 1. What can be certified about the private parts?

Use the [window computation](check_private_window.cpp) on the
[28 inputs](rsa-open.txt). Write
$$
r_i=C_i T_i,\qquad C_i=d_i s_i^2,\qquad t_i=\operatorname{sf}(T_i).
$$
Here $T_i$ contains all powers of the primes also dividing some other
row in $I$, $C_i$ contains the remaining prime powers, and $d_i$ is
squarefree. We use $\operatorname{sf}(r)$ for the positive squarefree
part after removing squares. The $C_i$ are pairwise coprime and
coprime to every $T_j$. All are nonsquares on the 28 inputs.

**In all 3,670,044 rows we have $d_i>2^{32}$.** First, a prime
$p\le W$ dividing $R_i$ also divides a row at $i+p$ or $i-p$ in
$I$. Thus all prime factors of $C_i$ exceed $W$. If $1<d_i\le W^2$
then $d_i$ must itself be prime.

For each $C_i$ form the vector of quadratic characters at the first
64 odd primes. Every entry is $+1$ or $-1$. If $C_i=p s_i^2$ for a
candidate prime $p$, its vector equals that of $p$. We checked **all
203,273,679 primes** between $W$ and $W^2$ against all the vectors.
[None matched](kernel-floor.txt). This is exact. A collision would
be inconclusive. The [screen](check_kernel_floor.cpp) sieves out
multiples of all primes through $W$, then looks up the full 64-bit
vector. No randomness or independence of characters is used.

For comparison, [Booker, Hiary and Keating](https://doi.org/10.1215/00127094-2856619)
give an explicit-formula approach to certifying squarefreeness under
GRH. Here we certify only a lower bound for the squarefree part by
excluding a finite set of possibilities. We do not assume GRH.

## 2. How many large squares are forced?

For a set $A$ of four anchors the fifth row must absorb every odd
valuation in their product. With $M=2xH+H^2$ this gives
$$
\operatorname{sf}\Big(\prod_{i\in A} t_i\Big)
\prod_{i\in A}d_i
=\operatorname{sf}\Big(\prod_{i\in A}r_i\Big)
\mid R_u,\qquad 0<R_u\le M .
$$
In particular, shared primes that occur to odd order across the
chosen four rows consume some of the same size allowance as the
private primes. For $J\subseteq A$ of size $j=2,3,4$ put
$$
F(A,J)=\operatorname{sf}\Big(\prod_{i\in A}t_i\Big)\prod_{i\in J}C_i .
$$
Substituting $C_i=d_i s_i^2$ and using §1 on the unmarked rows gives
$$
\prod_{i\in J}s_i^2\ \ge\
\frac{F(A,J)\,2^{32(4-j)}}{M}. \tag{1}
$$

The [computed bounds](square-profile.txt) give $F(A,J)\ge 2^{f_j}$
uniformly over all choices. For RSA-1024, $(f_2,f_3,f_4)=(883,1347,1819)$
and $M\le 2^{593}$. In general set
$$
q_j=\left\lfloor
\frac{f_j+32(4-j)-\lceil\log_2 M\rceil}{j}
\right\rfloor.
$$
Mark the $j$ **smallest** values of $s_i^2$. Their maximum is at
least their geometric mean, so at least $5-j$ of the four square
divisors are at least $2^{q_j}$. For RSA-1024 these exponents are
177, 262 and 306. In addition the two largest roots satisfy
$s_i s_l\ge 2^{q_4}$, since their product is at least the square root
of the product of all four roots. This last constraint will be useful
in §3.

### Certifying the minima without enumerating all quadruples

We factor only the shared parts $T_i$ here. The
[checker](check_square_divisors.py) verifies each factorisation by
multiplication and trial division of its prime factors.

1. Keep a prime only if it occurs in at most 12 of the $t_i$. Dropping
   other primes can only decrease $F$. Join two vertices when their
   retained prime sets intersect. The cutoff controls enumeration cost.
2. For any four selected vertices, the retained squarefree part
   factors over the connected components of their **induced** graph.
   No retained prime can occur in two different components.
3. Enumerate connected vertex sets of each size $a\le4$. Start at
   their least vertex and grow along edges. When considering possible
   next vertices, each branch excludes the preceding siblings. A
   connected target has a first available neighbour in the target
   at every step, giving exactly one branch.
4. For each such set and each $1\le b\le a$, its lowest cost with
   $b$ marks is its retained parity product times its $b$ smallest
   $C_i$. Keep the $\lfloor4/a\rfloor$ cheapest scores for each
   $(a,b)$, counted once per distinct set. An actual choice cannot
   use more components of that type. Unmarked components have cost
   at least one and may be dropped.
5. Minimise the product of available scores with total size at most
   four and exactly $j$ marks, using each score at most once. The
   calculation allows overlap or adjacency between different sets.
   This relaxation only lowers the minimum. Taking the floor of its
   binary logarithm gives $f_j$.

The output columns are the label, minimum bit length of $C_i$, then
$f_2,f_3,f_4$ and the numbers of connected sets of sizes 2, 3 and 4.
For RSA-1024 only 509,520 connected four-sets needed examination.

## 3. An explicit frequency bound for the two largest squares

Consider **all** $k$-bit integers. Put
$Y=2^{\lceil k/2\rceil}$, $m=2W+1$, $P=m(m-1)$, $V=4YW$,
$D=\lfloor\sqrt V\rfloor$. Assume $W\le Y/2\le x<Y$.
Write $h(n)$ for the bit length of $n\ge1$, an upper bound for
$\sum_{l=1}^n 1/l$ by dyadic grouping.

Count inputs with two distinct nonzero rows $R_i,R_l$ in $I$ and
positive integers $a\ge b$ satisfying
$$
a^2\mid R_i,\quad b^2\mid R_l,\quad
\gcd(b,2(l-i))=1,\quad ab\ge Q .
$$
The two largest private roots above satisfy these conditions for
$Q=2^{q_4}$. A prime dividing $b$ is odd and cannot divide $l-i$,
since it would also divide the other row.

We claim that the number of inputs is at most
$$
P h(D)\left(\frac{8Y^2}{Q}+4YW\right). \tag{2}
$$
For the first offset put $v=\max(1,|i|)$. The sign of $R_i$ is fixed
and $r_i\le4Yv$. There are at most $4Yv/a^2$ possible signed values.
Given one, $0\le 2ix+i^2-R_i=N-x^2<2Y$ restricts $x$ to an interval
of length at most $Y/v$, using $x<Y$ for $i=0$. The identity
$$
R_l=R_i+(l-i)(2x+i+l)
$$
fixes $x$ modulo $b^2$. Thus each row value gives at most
$1+Y/(vb^2)$ values of $x$, each determining $N$.

Sum the term from 1 over $b\le a\le D$, obtaining $4YW h(D)$.
For the other term use $\sum_{b\ge z,\ b\ge1} b^{-2}\le2/z$ for
$z>0$, with $z=Q/a$. This gives $8Y^2h(D)/Q$. Summing over ordered
offset pairs proves (2), without assuming independence of the rows.

## 4. A bound without any private-part test

The same two-coordinate count gives a weaker bound for **every**
possible completion in the specified ranges. It covers inputs with
very different prime sharing, including additional dependencies.

Let $T=2^t\le Y/2$. Discard $r_0<T$ or $r_1<T$ at cost at most
$2YT$ inputs by counting remainders in each bucket. Every other
row in $I$ has absolute value at least $x$, and $r_0+r_1=2x+1$.
Consequently the four anchors have product at least $(Y/2)^3 T$.

Write $r_i=z_i a_i^2$ with $z_i$ squarefree. Put
$g_{il}=\gcd(z_i,z_l)$ and $L_{il}=a_i a_l g_{il}$. For each
prime present in $c$ of the four $z_i$, we have
$\binom c2\ge\lfloor c/2\rfloor$. Thus
$$
\left(\prod_{\{i,l\}\subset A} L_{il}\right)^2
\ \ge\ \frac{\prod_{i\in A}r_i}
{\operatorname{sf}(\prod_{i\in A}r_i)}
\ \ge\ \frac{(Y/2)^3 T}{2YH+H^2}.
$$
Take $Q=2^q$ with $Q^{12}(2YH+H^2)\le (Y/2)^3 T$. At least one
of the six pairs has $L_{il}\ge Q$.

### Counting a pair with a shared factor

Orient the pair so $a=a_i\ge b=a_l$ and put $g=g_{il}$.
We may relax to any $a,b,g\ge1$ with $abg\ge Q$,
$ga^2\mid R_i$, $gb^2\mid R_l$. For fixed $a,b,g,i,l$ the count
in §3 now gives at most
$$
\frac{4Y^2\gcd(2|l-i|,gb^2)}{a^2 b^2 g^2}
+\frac{4YW}{g a^2} .
$$
Indeed the progression for $x$ is either empty or has step
$gb^2/\gcd(2|l-i|,gb^2)$. The second term sums to at most
$4YW P h(D)h(V)$ using $b\le a\le D$ and $g\le V$.

For the first term write $r=|l-i|$. We have
$$
\gcd(2r,gb^2)\le
2\sum_{\substack{\alpha\beta\mid r\\\alpha\mid g,\ \beta\mid b^2}}
\alpha\beta .
$$
The gcd of $r$ and $gb^2$ itself has such a splitting. At most
$2m(m-1)/(\alpha\beta)$ ordered pairs have difference divisible by
$\alpha\beta$. Hence after summing over pairs the gcd costs at most
$4P$ per allowed $(\alpha,\beta)$, where $\alpha\beta\le2W$.

Write $\beta=d e^2$ with $d$ squarefree. Then $\beta\mid b^2$ iff
$de\mid b$. For fixed $\alpha,\beta$ the sum of $1/(abg)^2$
over eligible triples is at most
$$
\frac{2 h(D)^2}{Q\alpha d e}.
$$
First sum $g=\alpha j\ge Q/(ab)$ with the inverse-square tail from §3,
then sum $1/a$ and $1/b$ with the latter restricted to multiples of
$de$. Summing the reciprocal weights over $\alpha,d\le2W$ and
$e\le\sqrt{2W}$ proves the overall upper bound
$$
2YT+4YW P h(D)h(V)
+\frac{32Y^2 P h(D)^2 h(2W)^2 h(\lfloor\sqrt{2W}\rfloor)}{Q}. \tag{3}
$$
The checker minimises this bound over dyadic $T$ using the largest
allowable dyadic $Q\ge1$ for each. For 1024 bits it uses $t=453$,
$q=116$, giving at most $2^{-48}$ of all 1024-bit integers.

### A comparison for balanced semiprimes

When $k=2l\ge128$ one may restrict the population to $k$-bit
products of two **distinct** $l$-bit primes. By
[Rosser and Schoenfeld, (3.4) and (3.5)](https://doi.org/10.1215/ijm/1255631807),
at least $Y/(5\log Y)$ primes lie in $(3Y/4,Y)$, using natural logs.
Indeed $\pi(Y)>Y/\log Y$ and
$\pi(3Y/4)<(3Y/4)/(\log Y-2)\le 4Y/(5\log Y)$.
Distinct pairs in this interval already give at least
$Y^2/(100\log^2 Y)$ different products of the required bit length.
Thus multiplying the full-population fraction by $50l^2$ suffices.

| Bit length | Two-row event, all integers | Two-row event, balanced semiprimes | Any completion, all integers | Any completion, balanced semiprimes |
|---:|---:|---:|---:|---:|
| 1024 | $2^{-259}$ | $2^{-235}$ | $2^{-48}$ | $2^{-24}$ |
| 1536 | $2^{-448}$ | $2^{-423}$ | $2^{-106}$ | $2^{-81}$ |
| 2048 | $2^{-640}$ | $2^{-614}$ | $2^{-164}$ | $2^{-138}$ |

The first two columns use $q_4$ for RSA-1024, RSA-1536 and RSA-2048,
respectively. The last two depend only on bit length and the windows.
We assume no distribution for how RSA challenge numbers were selected.

## 5. Verification and next question

Run from this directory with Python 3.10+, SymPy, GMP and C++17.
The initial three computations are separate from the ordinary test
suite. The shared-part files are temporary. OpenMP is optional.

~~~sh
set -e
parts=$(mktemp -d)
g++ -O3 -std=c++17 check_private_window.cpp -lgmpxx -lgmp -o "$parts/window"
g++ -O3 -std=c++17 -fopenmp check_kernel_floor.cpp -lgmpxx -lgmp -o "$parts/floor"
while read -r label n
do
    echo "$label $n" | "$parts/window" 65536 --shared > "$parts/$label"
    python3 check_square_divisors.py --profile "$label" "$parts"
done < rsa-open.txt > "$parts/profile"
diff -u square-profile.txt "$parts/profile"
"$parts/floor" "$parts" < rsa-open.txt > "$parts/floor-results"
diff -u kernel-floor.txt "$parts/floor-results"
python3 check_square_divisors.py > "$parts/checks"
diff -u square-divisor-checks.txt "$parts/checks"
~~~

The ordinary runner checks small graphs by brute force, tests counts
including noninvertible progression steps, and recalculates the
[exponents](square-divisor-checks.txt) from the two heavy outputs.
The columns give the RSA suffix, $q_2,q_3,q_4$, the exponents of
the two fraction bounds from (2), $t,q$ from (3), then the two
exponents from (3). A dash skips the balanced comparison for odd bit
lengths. A separate run using a different set of 64 auxiliary primes
also gave zero matches. An independent enumeration growing and
deduplicating sorted connected sets agreed on every graph count and
every $f_j$.

A sufficient test for exclusion at one input is for the product of
the **four smallest** $d_i$ to exceed $M$. On RSA-1024 a uniform
$d_i>2^{149}$ would suffice since $M<2^{593}$. The current
$2^{32}$ floor leaves a large gap. A sharper test could
certify upper bounds on the two largest private square roots directly
or use the required common fifth residue before trying to certify
each squarefree part separately. This leaves the
[fixed-support power-saving problem](fifth-prime.md#5-a-sufficient-cancellation-estimate-for-a-power-saving)
open for general inputs.
