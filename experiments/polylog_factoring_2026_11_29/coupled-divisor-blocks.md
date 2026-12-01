# Searching a divisor interval with magnitude and low bits enforced together

The [collective level test](batched-lehman-levels.md) implements the batch operation left open here. A shared baby-step table covers many signed level runs, including the exact square test for a prescribed interval of weighted sums.

For an odd public integer $N$ and an interval, the [implementation](coupled_divisor_blocks.py) finds all divisors in the interval. It enforces $e=N/d$ and $de\equiv N\pmod {m^2}$ together on progressions of candidate divisors, using rational arithmetic. Some large intervals finish in a single test. On general balanced inputs the cost of treating residue classes separately uses up the gain in block width. There is also a lower bound for algorithms that visit every integer level of the polynomial approximations described below.

The previous [multiplication-cut study](parity-multiplication-cut.md) bounded the rank of a representation of the low product bits. This test uses the actual curved equality while searching. The repository's [earlier product bands](../../notes/shared_collision_nov26.md) already considered weighted sums and fixed-level square congruences. Hiary proved an interval test by rational approximation to the reciprocal, and Coppersmith's lattice method already handles a specified balanced-divisor window of order $N^{1/4}$ up to the usual constants and localization. Here the questions are what is gained by branching on low bits while approximating, and how many candidate divisors each explicitly tried level can cover. [Hiary, §2](https://arxiv.org/pdf/1408.2608#page=2) · [Coppersmith](https://doi.org/10.1007/s001459900030) · [Coppersmith, Howgrave-Graham and Nagaraj on divisors in a prescribed residue class](https://dominoweb.draco.res.ibm.com/reports/rc23466.pdf)

## One progression gives an exact test

Take a candidate progression $d(x)=d_0+mx$, $0\le x\le B$, with $d_0$ odd and $m$ a positive power of two, $m\ge2$. Compute $e_0=Nd_0^{-1}\bmod m^2$ and $a=-Nd_0^{-2}\bmod m$. Expanding the inverse to first order modulo $m^2$ gives, at any true hit,

$$
e=e_0+ma x+m^2z,\qquad
z(x)=\frac{N/d(x)-e_0-ma x}{m^2}\in\mathbb Z.
$$

Conversely, an integral $z(x)$ gives an integer partner $e=N/d(x)$. Throughout a progression the algorithm uses public $N,d_0,m,B$.

Choose an integer slope numerator $P$ and positive denominator $Q$ from the continued fraction of the secant slope of $z$, which is $-(N/(d_0 d(B))+a)/m$. At a hit $T(x)=Qz(x)-Px$ is an integer. Its maximum over integer $x$ is at an endpoint by convexity. Its minimum follows from a binary search for the first nonnegative forward difference. The implementation tries convergents and keeps the shortest integer range, including the case where the range is empty. For each remaining integer $t$, the prospective divisors solve

$$
(d_0+mx)\big(q_0+q_1x\big)=QN,\qquad
q_0=Qe_0+m^2t,\quad q_1=Qma+m^2P.
$$

This is quadratic or linear, solvable by exact integer arithmetic. Each root in the progression is checked by division. A node with more than four candidate levels subdivides. The two search orders split either the progression into even and odd indices, or the interval into two consecutive pieces.

**Guaranteed local scale.** For $B\ge1$ some convergent has $1\le Q\le B$ and $|Q s-P|\le 1/B$ for secant slope $s$. The secant exceeds $z(x)$ by exactly $Nx(B-x)/(d_0d(B)d(x))$. The resulting level range has length at most

$$
1+\frac{N B^3}{4d_0^2 d(B)}.
$$

When $d_0\asymp\sqrt N$, a branch therefore handles $B\asymp N^{1/6}$ progression steps in polynomial bit cost with a sufficiently small constant. Its physical width is $mB$. A contiguous interval covering all odd residues modulo $m$ uses $m/2$ such branches when processed class by class. Charging for them restores the same guaranteed scale per unit of work as the unlifted tangent estimate. This calculation leaves room for unusually favorable secant slopes, which the implementation exploits.

## Curvature limits any cover that lists the integer levels

Fix a balanced band $D\le d(x)\le 2D$, $D\asymp\sqrt N$. A leaf can choose its own progression, $Q\ge1$ and integer polynomial $P(x)$. Suppose it covers the progression by individually trying all integers from the minimum to the maximum of $T(x)=Qz(x)-P(x)$ over its integer indices. Charge one unit for the leaf and one per such integer. If the range has width $R$, the charge is at least $\max(1,R)$. This includes empty ranges. Internal subdivisions can alternate between interval and residue splits.

For affine $P$, take $h=\lfloor B/2\rfloor$. The exact midpoint gap is

$$
\frac{T(0)+T(2h)}2-T(h)=
\frac{QN h^2}{d_0 d(h)d(2h)}.
$$

Therefore $R\ge QN h^2/(2D)^3$. A constant-level leaf can cover at most $O(N^{1/4})$ candidate divisors, for every residue stride $m$ and slope. More generally $B+1=O(N^{1/4}(1+\#\text{levels}))$. A full cover of $W$ distinct odd candidates costs $\Omega(W/N^{1/4})$ leaves plus level tests. For $W\asymp\sqrt N$ this is $\Omega(N^{1/4})$. The cover bound applies when certifying an empty interval or listing all divisors by this procedure. Finding a factor early on a favorable input can be much cheaper.

**Allowing a higher-degree numerator.** The same cover bound holds for $P\in\mathbb Z[x]$ of any bounded degree, with constants depending on that bound. For degree $r\ge2$ and leading coefficient $c\ne0$, put $h=\lfloor B/(r+1)\rfloor$. For any $j\ge2$ with $jh\le B$, the $j$-th forward difference of $z$ at step $h$ is

$$
\Delta_h^j z(0)=\frac{(-1)^j j! N m^{j-2}h^j}{\prod_{i=0}^{j}d(ih)}.
$$

This is the finite-difference formula for the reciprocal after subtracting an affine function. A $j$-th difference of values in a range of width $R$ is at most $2^{j-1}R$ in absolute value. If $QN m^{r-2}\le D^{r+1}/2$, comparison with $\Delta_h^r P(0)=r!c h^r$ forces $R\gg_r h^r$. If $QN m^{r-2}> D^{r+1}/2$, use $\Delta_h^{r+1}P=0$ to get $R\gg_r mh^{r+1}/D$. Thus a constant-level leaf with a genuinely nonlinear numerator covers only $O_r(1+(D/m)^{1/(r+1)})$ indices. With variable $R$, these inequalities also give $B+1=O_r(N^{1/4}(1+\#\text{levels}))$. Finite differences here use sampled indices, so taking the exact minimum on the discrete progression gives the same obstruction.

The result allows low bits and locations to be selected adaptively. It concerns a constant denominator on each leaf and separate tests of the integers between two extrema. Algorithms that test many levels collectively or use a different representation fall outside it. Harvey's baby-step/giant-step search over factor-dependent linear forms is a concrete literature example of a different cost model. [Harvey](https://arxiv.org/abs/2010.05450)

## What the executable comparison measured

Run the [independent divisibility checks and comparison](check_coupled_divisor_blocks.py) with Python 3. The two traversals share the admissibility test, four-level cutoff, and exact quadratic solver. Both returned the direct-division results on 1,497 small intervals, including square inputs and singletons. An additional 300 random progressions check the computed level ranges against direct rational evaluation, as well as the finite-difference identities where the progression is long enough.

The comparison uses four reproducible balanced semiprimes per operand size and nine intervals per semiprime, each of width approximately $N^{1/4}$. Eight interval locations are public grid points. The ninth is deliberately selected to contain the known smaller factor as a positive control. Every answer is checked independently by trial division. Nodes and quadratic-level tests measure different operations. The choice of continued fraction and the arithmetic inside a node also cost time.

| Operand bits | Intervals | With a factor | Residue nodes / levels | Location nodes / levels |
|---:|---:|---:|---:|---:|
| 12 | 36 | 7 | 36 / 49 | 36 / 49 |
| 16 | 36 | 4 | 44 / 86 | 44 / 86 |
| 20 | 36 | 4 | 84 / 142 | 84 / 127 |
| 24 | 36 | 4 | 146 / 234 | 142 / 205 |
| 28 | 36 | 4 | 202 / 338 | 216 / 336 |
| 32 | 36 | 4 | 390 / 508 | 380 / 458 |
| **Total** | **216** | **27** | **902 / 1,357** | **902 / 1,261** |

Two larger controls use the public center $\lfloor\sqrt{2N/3}\rfloor$, where the tangent slope of $N/d$ is close to $-3/2$. The radius is $\lfloor N^{1/4}\rfloor$ halved and rounded down. On the 123-bit product of $2305843009213693951$ and $3458764513820540933$, one quadratic recovered the smaller factor from a block of 1,680,496,771 integers. The primes were deliberately chosen with ratio close to $3/2$. On the separate 511-bit integer $(2^{255}-19)(2^{256}-2^{32}-977)$, the level range was empty at the root, certifying a block of 286,142,222,517,866,327,586,855,861,304,318,312,415 integers without a quadratic test. Both are favorable rational-slope examples. The finite comparison supplies no evidence of an advantage from residue splitting on general balanced intervals, and the cover bound excludes a polynomial full-band scan with the tested kind of level enumeration.
