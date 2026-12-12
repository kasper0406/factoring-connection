# A shifted parabola attains the quarter-power exponent

**Unconditional construction.** Six fixed **positive** offsets from $x=\lfloor\sqrt N\rfloor$ give a minimal square dependency and proper unit split on $\Theta(X^{1/4})$ distinct composite inputs in $[X,2X)$. This matches the exponent in the [conditional upper bound on page 4](../../relation-bounds.tex). The [centred parabola obstruction](closed-cycles.md) requires its centring hypothesis. There is no claim of infinitely many semiprimes.

## The family

For integers $w\ge1164800$ put
$$
C=6988800,\qquad x=3w^2+436w-4368,\qquad t=-Cw,\qquad N=x^2-t.
$$
Since $0<Cw<2x+1$, this is the floor square-root bucket. It lies on $x=((t-h)^2-D)/(2K)$ with $K=C^2/6$, $h=436C/6$, $D=h^2+8736K$.

| Offset $v$ | $(x+v)^2-N$ |
|---|---|
| 10400 | $20800(w+16)(3w+52)$ |
| 11648 | $23296(3w+52)(w+28)$ |
| 16800 | $100800(w+28)(w+48)$ |
| 19968 | $119808(w+48)(w+39)$ |
| 13650 | $81900(w+39)(w+21)$ |
| 10752 | $64512(w+21)(w+16)$ |

Write $A=\prod_v(x+v)$ and take the positive square root of the product of the rows,
$$
B=175835971584000(w+16)(3w+52)(w+28)(w+48)(w+39)(w+21).
$$
Direct polynomial multiplication and division in $\mathbb Z[w]$ give
$$
F=3w^2+676w+8112,\quad G=3w^2+196w+2352,\qquad
N=FG,\quad F\mid A-B,\quad G\mid A+B.
$$
If $\gcd(2A,N)=1$, no prime of $N$ divides both signs. The two gcds are therefore exactly $F,G$, both proper. At $w=1165223$ the six rows are minimal and the resulting factors are prime,
$$
16595373491875845557992609=4074021618047\cdot4073462305247.
$$

## How to find the cycle

In rational coordinates take $D=h^2+k$, $K=k\ne0$. Sharing a root at $t=uv$ requires
$$
L(u,v)=(uv)^2-2huv+k(u+v-1)=0.
$$
As in the [centred calculation](closed-cycles.md), the directed edge maps to $(u,1+2u(uv-h)/k)$ on
$$
y^2=((k-2hu)^2-4ku^2(u-1))/k^2.
$$
For a smooth cubic, stepping along edges adds $T=(0,1)$, by the chord of slope $2(uv-h)/k$ and reflection. The tangent at $T$ gives abscissa $1$ for $2T$. Successive neighbours of $v$ sum to $2h/v-k/v^2$ by Viète. Thus $3T$ has abscissa $r=2h-k$, and $4T$ has abscissa $2h/r-k/r^2-1$ for $r\ne0$. Equating this last value to $1$ gives $k=r^2/(r-1)$ and $2h=k+r$. Then $4T=-2T$ since $2T\ne O$, and $T$ has order six since $2T$ and $3T$ are finite.

Take an edge $u,v$ and compute in both directions by the product of neighbouring roots,
$$
c=\frac{k(v-1)}{uv^2},\quad d=\frac{k(c-1)}{vc^2},\quad
f=\frac{k(u-1)}{vu^2},\quad e=\frac{k(f-1)}{uf^2}.
$$
Require nonzero denominators and six distinct nonzero offsets. Substitution gives
$$
uvcdef-rk=\frac{(uv-r/(r-1))L(u,v)}{(u-1)(v-1)}.
$$
The leading product $rk/k^6$ is square precisely when $r/(r-1)$ is square. Set $r=s^2/(s^2-1)$ and try small rational $s,u$, retaining square discriminants in $v$. The choice $s=10/3$, $u=25/21$, $v=4/3$ gives a smooth cubic and the cycle
$$
(25/21,4/3,25/13,16/7,25/16,16/13).
$$
Multiply offsets and $x$ by $8736$ and $t$ by $8736^2$. Choosing the scaled $t=-Cw$ gives the integral family above. The displayed row factorisations also verify closure directly, independently of the group law.

## Density and minimality

The only possible common primes of $N$ and $2A$ divide their nonzero polynomial resultant. The [exact check](check_shifted.py) factors that integer and counts residues satisfying the unit condition.

| Prime | 2 | 3 | 5 | 7 | 11 | 13 | 23 |
|---|---|---|---|---|---|---|---|
| Allowed residues | 1 | 2 | 5 | 5 | 9 | 11 | 21 |

By the Chinese remainder theorem the unit proportion is exactly $45/299$ over a period.

At most $O(\log W)$ parameters up to $W$ fail minimality. Every proper nonempty subset cuts at least two cycle edges. In its product each cut linear form occurs once. If that product is square, every prime of odd valuation in any cut form divides a row coefficient or a nonzero determinant of two linear forms, since a common prime divides their determinant. Hence two distinct cut forms satisfy
$$
aw+b=du^2,\qquad cw+e=fv^2
$$
for $d,f$ in a fixed finite set of positive squarefree integers. Eliminating $w$ gives $(cdu)^2-acdfv^2=cd(cb-ae)\ne0$. If $acdf$ is square this factors over the integers. Otherwise the [fixed-norm argument](README.md) gives $O(\log W)$ possibilities. Sum over the 62 subsets. Minimality concerns these six rows alone.

Since $N(w)$ is strictly increasing with leading term $9w^4$, the number of minimal unit splits from this family in $[X,2X)$ is
$$
\frac{45}{299}(2^{1/4}-1)(X/9)^{1/4}+O(\log X).
$$
This is a proportion $\Theta(X^{-3/4})$ on uniform integer inputs. For a supplied $N$, compute $x=\lfloor\sqrt N\rfloor$, recover $w=(N-x^2)/C$ and check integrality, range and the formula for $x$. This recognition needs no supplied factor. Once it succeeds the two polynomial factors are available immediately, as anticipated by the [sign partition](polynomial-splits.md).

Run `python3 check_shifted.py` with SymPy. In the fixed input interval $[2^{84},2^{85})$ monotone inversion brackets the entire image. Of 229,090 matches, 34,478 were units and all of those passed every proper subset and both gcd checks. The [recorded output](shifted-checks.txt) is a finite consistency check.

**Important limitation.** Outside these six rows the offset 9600 already gives the square $(240w+2880)^2$ and recovers both factors. See the [parity rule for shortcuts](cycle-shortcuts.md) and a [five-cycle with full-window uniqueness](five-cycle.md).
