# Eleven unit rows and a dependency invisible to fixed polynomial gcd tests

**Unconditional example.** Fix any finite list of integer polynomials $H_j(x,U)$, with arbitrary degrees. For $\Theta(X^{1/8})$ distinct inputs from the family below in $[X,2X)$, all of the following hold.

* All eleven positive offsets $1,\ldots,11$ at $x=\lfloor\sqrt N\rfloor$ are units modulo the odd input $N$.
* The only nonempty square subproduct uses exactly $1,5,6,9,11$. Its two gcds are proper.
* Every $\gcd(N,H_j(x,x^2-N))$ is either 1 or $N$.

The surviving progression depends on the list. This attains the residual exponent of the [quadratic-test bound](finite-tests.md) even against arbitrary fixed degrees. The factorisation is still easy with one extra square root, so this is a separation between restricted operations.

## The family

For integers $w\ge2$ set $s=w^2$ and
$$
x=100s^2-25s-9,\qquad
N=(x+1)^2-60-400s=P(s)=10000s^4-5000s^3-975s^2+4.
$$
Here $0<60+400s<2x+1$ for $s\ge4$. Hence $x$ is the floor square root and every residual is positive. Write $U=x^2-N$. Both $x,U$ are polynomials in $s$ and $U+2x+1=60+400s$, so this is a fixed parabola in the base plane.

| Offset | $(x+i)^2-N$ |
|---:|---|
| 1 | $20(20s+3)$ |
| 5 | $4(10s+1)(20s+3)$ |
| 6 | $5(10s+1)(20s+1)$ |
| 9 | $4(20s-1)(20s+1)$ |
| 11 | $100s(20s-1)$ |

Take $A=\prod_i(x+i)$ over these five rows. Their product of residuals equals $B^2$ with
$$
B=400w(10s+1)(20s-1)(20s+1)(20s+3).
$$
Define
$$
F_\pm=100w^4+25w^2+2\ \pm\ (100w^3+10w).
$$
Polynomial multiplication and division give $N=F_-F_+$, $F_-\mid A-B$ and $F_+\mid A+B$. Both factors exceed one. When $\gcd(2A,N)=1$, no prime of $N$ divides both signs, so the two gcds are exactly $F_-$ and $F_+$.

**How the pattern was found.** Use the [shifted neighbour equation](shifted-cycles.md#how-to-find-the-cycle) with $k=25/2$, $h=55/8$. The path starts at $0,1,5/4,2,5/2$ and the next neighbour is $3/2$. Its dangling root is $15/4$. Put $t=15/4+25w^2$ and scale offsets and the centre by 4, and $t$ by 16. The centre becomes $x+1$. Moving to the floor bucket adds one to the offsets. In contrast with a [closed cycle](cycle-shortcuts.md), the last edge needs a square substitution.

## The entire window

Only $O(\log W)$ parameters $2\le w\le W$ have an extra dependency. To see this, strip $s=w^2$ from rows 7 and 11. The six remaining rows outside the table above become, in order $2,3,4,7,8,10$,
$$
5(40s^2+70s+9),\quad 4(100s^2+75s+8),\quad
(10s+3)(60s+7),\quad 100(12s+1),\quad
1400s^2+50s-3,\quad 1800s^2-50s-3 .
$$
Each is coprime over $\mathbb Q[s]$ to every other stripped row, including those in the path. The quadratics have nonzero discriminant. For any participating outside row, all its odd-valuation primes must divide fixed nonzero resultants with other rows. It must therefore be one of finitely many squarefree constants times a square. For a quadratic in $s$ this costs $O(\log W)$ possibilities by the [fixed-norm argument](README.md#stronger-density-statement) with $s\le W^2$. Apply the same argument to $12w^2+1$ for row 7.

Within the path, every proper nonempty subset cuts a shared linear factor $as+b$ with $ab\ne0$. All its odd-valuation primes must divide a coefficient or a nonzero determinant with another linear factor. The same argument for $aw^2+b$ applies. This proves uniqueness outside the stated exceptions, regardless of unit conditions.

## Why the polynomial tests fail together

The primitive polynomial $P(s)$ is irreducible modulo 11. Its reduction has degree four and $\gcd(P,s^{121}-s)=1$ there, excluding factors of degree one or two. Hence $P$ is irreducible over $\mathbb Q$.

After substitution any fixed test becomes $h(s)\in\mathbb Z[s]$. If $P\mid h$ over $\mathbb Q$, Gauss's lemma gives divisibility over $\mathbb Z$ and the gcd is $N$. Otherwise the gcd divides the absolute nonzero resultant of $P,h$. Include the eleven additional tests $x+i$ in this second case, since each has degree two.

Take $w$ odd and divisible by every odd prime in the finite set of nonzero resultants. Then $N$ is odd and $N\equiv P(0)=4$ at every such odd prime. Thus every second-case gcd is one, including all eleven unit checks. This progression has fixed positive density. Since $P(w^2)$ is increasing with leading term $10000w^8$, it gives $\Theta(X^{1/8})$ distinct inputs in each sufficiently large dyadic interval even after discarding the uniqueness exceptions.

## What breaks the obstruction

On an independent input compute $x=\lfloor\sqrt N\rfloor$ and test
$$
s=\frac{(x+1)^2-N-60}{400}
$$
for integrality and being a square. Check $w=\sqrt s\ge2$ and the formula for $x$, then evaluate $F_\pm$. No factor or relation search is required. The two polynomial factors exchange under $w\mapsto-w$ while every polynomial in $x,U$ stays fixed. The resultant argument above is what turns this symmetry into a statement about gcds.

For $w=39$, $N=53502496630400029=225449837\cdot237314417$ is a semiprime. The [checker](check_hidden_square.py) verifies both primes, all eleven units, all 2,047 nonempty subsets and the gcds. [Recorded results](hidden-square-checks.txt) also include exceptions and a fixed menu of unsuccessful tests. There is no assertion of infinitely many semiprimes. The construction covers a vanishing fraction of independently supplied integers and leaves methods using division, square roots, growing lists or input-dependent polynomials outside the obstruction.
