# Adaptive bit queries with long exposed gaps

**Proposed unconditional extensions.** The [fixed-width proof](bounded-gaps.md) controls every gap. Two classes that allow unbounded gaps also admit a positive constant in the row bound. The second class shows where the fourth-moment estimate itself runs out of strength.

Retain the [full-leaf model and row hypotheses](dispersed-masks.md#statement) with aligned blocks of $2^m=X^{\beta+o(1)}$ integers. The transcript now allows arbitrary adaptive individual bit queries among the $m$ positions subject to either condition below on every leaf. Write $L=\sqrt{\log X\log\log X}$ and $\mathcal L=e^L$. Up to $\mathcal L^c$ rows are chosen on each leaf. We count the fraction of inputs on that leaf with a zero row or any row lacking a prime of odd valuation absent from all other rows.

1. **Arbitrary masks with a strict majority free.** Suppose at least $\rho m$ bits remain free for fixed $1/2<\rho\le 1$. Choose an integer $t\ge 3$ with $\rho' = \rho-(1-\rho)/t>1/2$. The fraction is at most $\mathcal L^{c-\beta/(4tc)+o(1)}$. For example, $\rho=2/3$ permits $t=3$.
2. **Alternating equal runs.** Suppose the free positions include the free part of a periodic mask with $w$ free bits followed by $w$ exposed bits, truncated at the ends with arbitrary phase. The phase and $1\le w\le W\log X/L$ can depend on the leaf, with $W>0$ fixed. Put $a=\log_2(4/3)$ and $\lambda=\min\{1/(2c),a/W\}$. The fraction is at most $\mathcal L^{c-\lambda\beta/8+o(1)}$.

For example, after revealing the square-root bucket and upper bits as in the [pair result](dispersed-masks.md#statement), use $\beta=1/2$. The second bound excludes every square dependency on all but $o(X/\log^2 X)$ inputs if $c<\min\{1/\sqrt{32},a/(16W)\}$. No claim about general factoring complexity follows.

## Window estimates

For dyadic $Q=2^s\ge2$ write $F(q)$ for the sum of absolute characteristic function values on reduced numerators as in the [odd-modulus estimate](dispersed-masks.md#leaf-structure-and-odd-moduli). Select disjoint windows of $2s$ consecutive bit positions. If $G$ is the characteristic function of the selected free bits in one window, shifting the window down to start at zero permutes reduced numerators at odd moduli. For $k$ free bits arranged in $r$ maximal consecutive runs in this window,

$$
\int_0^1 |G|^2=2^{-k},\qquad
\int_0^1 |G|^4\le 2^{-k}(3/4)^r .
$$

Indeed the signed difference of two pairs of fair bits has weights $(1,4,6,4,1)/16$. Conditional on the incoming carry, evenness or oddness at an internal bit costs $1/2$. At each run end one needs a prescribed residue modulo at least four, or exact cancellation at the last bit, costing at most $3/8$.

For $2\le Q\le R$ use the following choices.

* **Majority.** Set $R=2^{m/(2t)}$. Partition into $u=\lfloor m/(2s)\rfloor\ge t$ full windows and a remainder of length $v<2s$. The full windows contain at least $2su\rho-(1-\rho)v$ free bits, so the two richest have combined count at least $4s\rho'$. Apply the separated fraction estimate to each $G$ and Cauchy–Schwarz across these two windows. Dropping all other factors of absolute value at most one gives $\sum_{Q\le q<2Q,\ q\ \mathrm{odd}} F(q)\ll Q^{2-2\rho'}$.
* **Runs.** Set $R=2^{m/8-w}$. Take four windows starting at the first full free run start and then at spacings $2w\lceil s/w\rceil$. They fit since their last endpoint is at most $8(s+w)\le m$. Ignore any extra free bits outside the periodic pattern. Each window contains at least $s$ free bits and at least $s/w$ runs. Apply the separated fraction estimate to $G^2$ and Hölder with four exponents equal to four. This gives $\sum_{Q\le q<2Q,\ q\ \mathrm{odd}} F(q)\ll Q^{1-a/w}$ with an absolute constant.

## From windows to square dependencies

Repeat the [kernel split](dispersed-masks.md#counting-the-failures) with these values of $R$. Three uniformity checks matter.

* With $K$ free bits, $K\ge m/2-o(m)$ and there are at most $3^K$ differences. The pair count for kernels at most $2R$ saves a fixed power since $R(3/4)^K\le 2^{m/6}(3/4)^{m/2-o(m)}$ decays exponentially in $m$.
* For a prime above $Y=\exp(\log X/\sqrt{\log\log X})$, some interval of $\lfloor\log_2 Y\rfloor$ positions contains at least a third that many free bits by partitioning and discarding the remainder. Freeze the other bits. The interval's shift is invertible modulo this odd prime, so at most one assignment can work. The cost per prime is $O(Y^{-1/3})$.
* For the odd divisor in $(R/Y,R]$, take the Rankin exponent $\alpha=\lambda L/\log X$, using $\lambda=1/(2c)$ in the majority case. The [prime product](README.md#split-by-the-squarefree-kernel) remains $\exp(o(L))$ by monotonicity. The sum of $q^{\alpha-1} F(q)$ over odd $q\le R$ is $O(\log X)$, since each dyadic piece costs $O(1)$ by the window estimates, including equality $\alpha=a/w$. This factor is also $\exp(o(L))$.

The saving per row is therefore $\alpha\log(R/Y)$ in the natural logarithm, up to $o(L)$. Summing over the row list gives the stated bounds.

## A limitation of fixed moments

Take the exact periodic mask with $\log X/L\ll w=o(m)$ and $wL/\log X\to\infty$. At scales $s=\Theta(m)$ divisible by $w$, every $2s$-bit window has exactly $s$ free bits in at most $s/w+1$ runs. For any fixed integer $h\ge1$, an $h$-fold sum of values from a run of length $b$ has at most $h2^b$ values. Thus Cauchy–Schwarz on the sum distribution gives

$$
\int_0^1 |G|^{2h}\ge 2^{-s}h^{-s/w-1}=Q^{-1}\exp(-o(L)).
$$

Consequently bounds of the form $O_h(Q^2\int |G|^{2h})$ combined by Hölder over these full windows cannot supply a factor $\exp(-\Omega(L))$ below $Q$ at such scales. This is a limitation of that upper estimate. The actual rational sum could be much smaller. The next question is whether one can exploit the determinant prime restriction on denominators before applying separation, especially at complete periods. Arbitrary masks of density at most one half remain open in general.

Run [check_windows.py](check_windows.py) with assertions enabled. [Recorded output](window-checks.txt) covers majority window selection, phase and endpoint arithmetic, and exact second- and third-fold sum collisions for every nonempty nine-bit mask. These tests check finite inequalities only.
