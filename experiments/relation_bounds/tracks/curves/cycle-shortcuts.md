# Why closed cycles already expose a factor

**Unconditional for smooth shifted parabolas with a simple cycle.** Two examples suggest different shortcuts.

* In the [five-cycle](five-cycle.md), $x+60$ has a proper gcd with $N$.
* In the [six-cycle](shifted-cycles.md), a single extra offset gives
  $$(x+9600)^2-N=(240w+2880)^2.$$
  The two factors $x+9600\pm(240w+2880)$ are exactly the quadratics obtained from the six rows. The six-row dependency is minimal among its own rows, yet the wider window contains a singleton.

The following parity rule explains both without computing the sign partition.

## Statement

Take fixed rationals $K\ne0,h,D$, write $x=((t-h)^2-D)/(2K)$, $N=x^2-t$, and $R_u=t+2ux+u^2$. Suppose distinct nonzero rational offsets form a simple closed cycle of length $l\ge3$, with consecutive rows sharing roots at $t=uv$, and each row having two distinct roots. Assume the cubic below is smooth.

* If $l$ is odd there is a fixed rational $c$ such that $t-c^2$ divides both $N$ and $x+c$ over $\mathbb Q[t]$.
* If $l$ is even and the row product is a square in $\mathbb Q[t]$, there is a fixed rational $c\ne0$ such that $R_c$ is a square in $\mathbb Q[t]$. A nonsquare constant times a polynomial square could not yield a nonzero rational square at any rational parameter.

The shortcuts are rational. They need not occur at an integer offset inside a specified search window. They give polynomial factors of degrees $1+3$ and $2+2$, respectively. For integral $x,t,N$ and large $|t|$, clearing fixed denominators gives two integer factors with product a fixed multiple of $N$, each of absolute value strictly between 1 and $N$. Each must have a proper gcd with $N$, since otherwise the other would be a multiple of $N$. In the odd case a fixed multiple of $x+c$ also works by clearing the denominator in the polynomial quotient by the linear factor. The parameter $t=x^2-N$ is available once the bucket is known. These conclusions concern fixed families, with no bound on finding a suitable family for a general input.

## Proof

The edge equation and discriminant cubic are
$$
(uv-h)^2+K(u+v)-D=0,\qquad
E:\ y^2=K^2-4Khu+4Du^2-4Ku^3.
$$
Encode an edge by $(u,K+2u(uv-h))$. Its chord with $T=(0,K)$ has slope $2(uv-h)$ and third abscissa $v$. Reflection encodes the next edge by Viète. Hence the cycle is an orbit of translation by $T$, of exact order $l$ by distinctness. This is the shifted version of the [centred edge calculation](closed-cycles.md). For generic $P\in E$ write $u_i=u(P+iT)$ with indices modulo $l$. The same edge equation holds by the chord rule, hence wherever both coordinates are finite by polynomial continuation.

For $l=2j+1$, $jT$ and $(j+1)T$ are negatives with equal abscissa $c$. The edge equation gives $(c^2-h)^2+2Kc-D=0$, so $x(c^2)=-c$ and $N(c^2)=0$. This includes $l=3,c=0$.

For $l=2j$, the point $jT$ has order two, so $c=u(jT)$ is nonzero and the discriminant of $KR_c$ vanishes. It remains to show that the leading coefficient $c/K$ is a rational square.

Consider $\prod_{i=0}^{l-1}u_i$ as a rational function of $P$. The coordinate $u$ has simple zeros at $\pm T$ and a double pole at infinity $O$. In the orbit product the zeros and poles cancel at every translate, so the product is constant on the smooth projective curve. Evaluate at $P\to O$. The product of the two neighbours of $u_0$ in the edge equation gives
$$
u_{-1}u_0u_1=K+(h^2-D)/u_0\ \longrightarrow\ K .
$$
The remaining terms at $O$ pair by reflection except for $c$. Hence the leading coefficient of the cycle product is
$$
\frac{\prod_i u_i}{K^l}
=\frac{Kc}{K^{2j}}\left(\prod_{i=2}^{j-1}u(iT)\right)^2 .
$$
The offsets of the given cycle are one evaluation of this constant orbit product. Its square class after division by $K^l$ is exactly $c/K$. This proves the claim. In the two explicit examples the abscissae are $u(2T)=60$ and $u(3T)=9600$ in their respective scales.

[Exact checks for both shortcuts](check_five.py) · [Output](five-checks.txt). A remaining question is whether singular cubics or more general conics can escape both shortcuts. The argument does not classify disconnected unions of cycles with nonsquare individual leading products.
