# How fast can the elliptic derivative expose a factor?

The [CM derivative reduction](cm-derivative-value.md) uses one value of an odd derivative of order $a=2Nd+1$, where $d$ is the degree of the public coefficient algebra. Here a determinant computes that value in $\widetilde O(a)$ operations for fixed $d$. A second determinant gives a deterministic factor search in $\widetilde O(\sqrt p)$ ring operations for least prime factor $p$. The two algorithms take only public inputs. The second reaches the Pollard–Strassen scale, above the proven general $N^{1/5+o(1)}$ bound. The goal of classical polynomial time in $\log N$ remains open. [Bostan–Gaudry–Schost](https://specfun.inria.fr/bostan/publications/BoGaSc07.pdf) · [Harvey–Hittmeir](https://doi.org/10.1090/mcom/3708)

## Computing just the requested value

Take $f(x)=x(x-1)(x-\lambda)$ over a commutative coefficient algebra $R$. The invariant derivative sends $x$ to $2y$ and $y$ to $f'(x)$ on $y^2=f(x)$. Write $\partial^{2k+1}x=yP_{2k+1}(x)$. Applying two derivatives to $yP$ gives $yJP$, where

$$
JP=2f''P+6f'P'+4fP''.
$$

Use powers of $z=x-u$ as a basis and write $f(u+z)=\sum_{\ell=0}^3 f_\ell z^\ell$. In column $j$ the coefficient at row $j+\ell-2\ge0$ is $2(2j+\ell)(j+\ell-1)f_\ell$. Then $P_{2k+1}(u)=2(J^k)_{00}$. A path returning to 0 after $k$ steps can climb at most one place at a time and descend at most two. Reaching height $b$ requires at least $b+\lceil b/2\rceil$ steps. Thus the first $r=\lfloor2k/3\rfloor+1$ rows and columns suffice. If $f(u)=0$, the downward steps have length at most one and $r=\lfloor k/2\rfloor+1$ suffices.

Let $T_i(t)=\det(I-tJ_{[i,r)})$ with the interval restricting both rows and columns. Cramer's identity as a formal series gives

$$
P_{2k+1}(u)=2[t^k]\,T_1(t)/T_0(t).
$$

Set $T_r=1$, $T_{r+1}=T_{r+2}=0$. Expansion along the first row gives

$$
T_i=(1-tJ_{ii})T_{i+1}
-t^2J_{i,i+1}J_{i+1,i}T_{i+2}
-t^3J_{i,i+2}J_{i+1,i}J_{i+2,i+1}T_{i+3}.
$$

The three coefficients have bounded degree in $t$. A balanced product of the $3\times3$ companion matrices costs $O(M(r)\log(2r))$ ring operations for a polynomial multiplication cost $M$. Invert $T_0$ to precision $k+1$ by Newton iteration starting at 1. Its constant term is 1 even if $R$ has zero divisors. The implementation uses fast polynomial arithmetic modulo $N$ and a monic relation for $\lambda$, giving $\widetilde O(d^2 a)$ base-ring operations. The old row-by-row algorithm has quadratic worst-case work in $a$ for fixed $d$. The matrix/path interpretation has classical antecedents in elliptic continued fractions. The adaptation here evaluates at an arbitrary integer $u$ in the composite CM algebra, including algebras with nilpotents. [Flajolet, Combinatorial aspects of continued fractions](https://algo.inria.fr/flajolet/Publications/Flajolet80b.pdf) · [Evaluator](elliptic_resolvent.py)

## How large a fixed recurrence would exponentiation need?

Fix an odd prime $s$ of good reduction, work over a field of characteristic $s$, and put $h=(s-1)/2$. The subspace $V$ of polynomials of degree less than $h$ is $J$-invariant. The term raising degree from $j$ to $j+1$ has coefficient $2(2j+3)(j+2)$, first zero at $j=h-1$. Therefore $1,J1,\ldots,J^{h-1}1$ are a basis of $V$. For $L(P)=P(u)$ write $m_k=LJ^k1$. The rank of the infinite Hankel matrix $(m_{i+j})$ is the dimension of the span of the rows $LJ^i$ on $V$, because its first $h$ columns already test a basis. Any fixed $b\times b$ matrix yielding all $m_k$ by powering and a linear readout has Hankel rank at most $b$.

* If $f(u)\ne0$, then $LJ^i$ vanishes on $z^j$ for $j>2i$ and takes the nonzero value $4^i(2i)!\, f(u)^i$ on $z^{2i}$ whenever $2i<h$. This follows from the unique path using only downward steps of length two. These triangular rows give rank at least $\lceil h/2\rceil$.
* At a root of $f$, smoothness gives $f'(u)\ne0$. The maximal downward step has length one and the coefficient from $j$ to $j-1$ is $2j(2j+1)f'(u)$. It is nonzero for $1\le j<h$. The same triangular argument gives rank exactly $h$.

This gives a linear-in-$s$ lower bound at **every** coordinate for a fixed linear recurrence generating the full sequence from its start. An algorithm targeting a single index determined by $N$, a nonlinear addition law, or an index-dependent transition lies outside this proof. In the supersingular case the sequence eventually vanishes, so its initial terms matter to the statement.

For an independent check, $\partial^s=H_s\partial$ gives $m_{k+h}=H_s m_k$. Compute the first $h$ moments directly. In the ordinary case their generating polynomial over the denominator $1-H_st^h$ gives the exact rank after cancellation. In the supersingular case it is a polynomial and its degree plus one gives the rank. Across the 33,909 triples consisting of a prime $5\le s\le73$, a smooth $\lambda\in\mathbb F_s$, and $u\in\mathbb F_s$, every rank met the bound. There were 36 drops by one and all others had full rank. A larger ordinary example $(s,\lambda,u)=(101,62,23)$ has rank 48 out of 50. Thus full rank at all coordinates would overstate the result. [Rank and recurrence checks](check_elliptic_resolvent.py)

## A factor search using two consecutive integer residues

Choose any integer $\lambda$ with $\gcd(N,\lambda(\lambda-1))=1$ for an odd composite $N$. Taking $\lambda=-1$ always works. Set $u=0$ and $D_r=\det(-J_{[0,r)})$. Tridiagonal expansion gives $D_{-1}=0$, $D_0=1$ and

$$
D_{i+1}=4(i+1)^2(1+\lambda)D_i-b_iD_{i-1},
\qquad b_i=4i(i+1)(2i+1)^2\lambda .
$$

**Local threshold.** Modulo any prime $s\mid N$, the first $r$ for which $D_r=D_{r+1}=0$ is $(s-1)/2$ if the elliptic curve is supersingular and $s$ if it is ordinary. Once two consecutive values vanish, all later values vanish.

To see this, the $h$-dimensional block on $V$ has cyclic vector 1 and $J^h1=H_s$. Its characteristic polynomial is $z^h-H_s$. The next $h$ indices give the same characteristic polynomial. Reversing their order matches the diagonal entries by $i\mapsto s-2-i$ and the off-diagonal products by $i\mapsto s-1-i$. The edge between blocks has $b_h=0$. The isolated next index $s-1$ has zero diagonal and $b_{s-1}=b_s=0$. Consequently $D_h=-H_s$, $D_{2h}=H_s^2$, and $D_s=D_{s+1}=0$. Between block boundaries every $b_i$ is a unit, so a pair of zeros there would propagate backwards to the start of the block. At a supersingular prime $b_h=D_h=0$ already forces $D_{h+1}=0$. At an ordinary prime the two block determinants are units.

The predicate $\gcd(N,D_r,D_{r+1})>1$ is monotone. Its first true index is the smallest local threshold. Find it by doubling and bisection. A prime responsible for that change is either $r$ or $2r+1$, so taking gcds of these two integers with $N$ yields a proper factor, including when two distinct primes reach the threshold together. Indeed $r\le p$ for the smallest prime $p\mid N$, and $2p+1<p^2\le N$. Prime powers and multiple-prime inputs satisfy the same argument.

The transition is an index-dependent $2\times2$ matrix of degree at most four in its index. To evaluate a prefix of length $L$, form the matrix polynomial for a block of $\lfloor\sqrt L\rfloor$ successive indices, evaluate its four entries at the block starts by fast multipoint evaluation, and multiply the resulting numeric matrices. Polynomial remainders use monic divisors. This gives $\widetilde O(\sqrt L)$ operations and hence $\widetilde O(\sqrt p)$ for the search. On balanced semiprimes this is $N^{1/4+o(1)}$. GRH is unnecessary for this threshold algorithm. [Implementation](elliptic_prefix.py) · [Polynomial-coefficient matrix products and Cartier–Manin computations](https://specfun.inria.fr/bostan/publications/BoGaSc07.pdf)

## A complex-analytic identity that really does allow doubling

Kiepert's formula identifies a Hankel determinant of *consecutive* Weierstrass derivatives with an elliptic division polynomial, up to sign and the square of $\prod_{j=1}^{m-1}j!$. The normalized expression admits an $O(\log m)$ addition-chain evaluation at a point with $2y$ invertible. This is a distinct determinant from the one computing $P_a(u)$. [Ônishi, equation (1.2)](https://doi.org/10.1017/S0013091503000695) · [Division polynomial recurrences](https://eprint.iacr.org/2025/521.pdf)

The distinction has a small exact witness. Take $N=35$, $E:y^2=x^3-x$, and $P=(12,1)$ modulo 35. Its order-35 derivative $\partial^{35}x(P)$ is $28\bmod35$, giving the factor 7. The curve has eight points at each of 5 and 7. Since 35 is coprime to 8, $[35]P$ is finite at both primes. The normalized division polynomial is therefore a unit at both. The factorial prefactor, on the other hand, is zero at both. This rules out substituting this particular addition-chain identity for the selective derivative. It leaves open whether a different normalized minor has a fast addition law while retaining the forced inert-prime zero. The repository had already studied torsion-based tests and the limitations of the factorial and known-characteristic approaches. [Earlier curve analysis](../polylog_factoring_2026_11_27/cartier-paths.md) · [Earlier modular factorial audit](../../notes/trackC_tal_audit.md) · [Tal's known-prime factorial algorithm](https://eccc.weizmann.ac.il/report/2026/211/)

One can also differentiate the normalized Kiepert determinant cheaply by differentiating its circuit. Differentiating the unnormalized determinant replaces only its last row, since every other differentiated row duplicates the next one. At odd index $m=N$ the resulting normalized minor vanishes at every prime $s\mid N$ of good reduction. Indeed $[N]$ factors through Frobenius in characteristic $s$. Every affine zero of the odd division polynomial then has multiplicity divisible by $s$, by the pullback of the origin under $[N]$. No nontrivial two-torsion point is killed by odd $N$, so the $x$-coordinate is unramified at these zeros. Over the algebraic closure $\psi_N(x)$ is a scalar times an $s$th power, and its derivative is identically zero. This also kills Hasse derivatives of orders $1,\ldots,s-1$. Thus the most immediate adjacent minor loses the signal as well. [Debry on characteristic-$s$ division polynomials](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.881.pdf)

## Reproduction

Run the following from this directory with python-flint installed.

```sh
python check_elliptic_resolvent.py
python check_elliptic_resolvent.py --bench
```

The checks compared 225 scalar values and 27 values in CM algebras against direct differentiation, including prime powers and repeated roots. In the previous reduction's full case $N=35$, discriminant $-4$, $d=6$, $a=421$, the coefficient gcd was 7 at all three tested coordinates. The prefix algorithm matched 440 sequential prefix pairs and split all 761 tested smooth (semiprime, parameter) pairs, including squares and three tied thresholds for distinct primes. It also split three inputs with higher multiplicity or three distinct primes.

One illustrative timing used $N=1{,}000{,}003\cdot1{,}000{,}033$, $\lambda=3$, $u=7$. Both scalar algorithms used the same inputs and every value was checked. The direct baseline is a Python coefficient loop. The determinant code uses FLINT polynomial multiplication, so the timings include implementation differences.

| Derivative order | Direct (seconds) | Determinant (seconds) |
|---:|---:|---:|
| 513 | 0.014 | 0.0075 |
| 2,049 | 0.241 | 0.032 |
| 8,193 | 4.229 | 0.167 |

In a direct comparison with the repository’s previous implementation in the degree-six CM algebra (discriminant $-4$, same $N,u$), order 2,049 took 1.94 seconds directly and 0.63 seconds with determinants. Order 4,097 took 7.90 and 1.50 seconds respectively, with all six coefficients identical.

On the same input the two-residue search first triggered at 1,000,003 and recovered that factor in 0.79 seconds. This example illustrates the search from $N$ alone. Its asymptotic comparison is given above.
