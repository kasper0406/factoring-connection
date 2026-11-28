# Where the Fourier energy of the interval count lies

For $N=pq$ with distinct odd primes $p<q$ and $1\le k\le\lfloor\sqrt N\rfloor$, let
$$
 F_k(X)=\Phi_N(X)(1+X+\cdots+X^{k-1}),\qquad
 W=\int_0^1 |F_k(e^{2\pi i\theta})|^2\,d\theta .
$$
The desired odd-window density differs from $W/N$ by at most $k/N$. Squaring the signed coefficient sum inside each window preserves its parity because that sum is $0,1$ or $-1$. This suggests estimating a nonnegative integral. Here is what such a sampling approach would require. [Interval theorem and notation](cyclotomic-interval-density.md)

**Theorem.** Sample an angle with density $|F_k|^2/W$, or sample the corresponding normalized mass on *any* shifted $N$-point grid. Scan the integers within $A+2$ of its rounded index $N\theta$ and take gcds with $N$. For integer $A\ge2$ and $p>2A+4$, the success probability is at least
$$
 1-\frac{6}{A-1}-\frac{50k}{N}.
$$
An angle given to within $1/(2N)$ turn suffices. For example, after trial division through 4096, $A=128$ gives probability greater than $0.94$ for every admissible $k$, including $k=1$. A sampler within total variation distance $\eta$ loses at most $\eta$ in this bound.

An importance proposal with polynomial relative second moment would itself split $N$ in randomized polynomial bit time, using only its sampled angles. Independent uniform quadrature has relative second moment $\Omega(p)$ even if the polynomial values are free. These statements cover continuous angles as well as grids displaced from every primitive root.

## The two rectangles

For $S=\langle p,q\rangle$, over the entire integer line the coefficient at $s$ of $F_k$ is $\mathbf1_S(s)-\mathbf1_S(s-k)$. This follows from Moree's power series for $\Phi_{pq}/(1-X)$. The degree is $N-p-q+k<N$ and all coefficients are $0,\pm1$. Thus $W$ is the number of nonzero coefficients. Up to the first $k$ coefficients, counted by $M(k)=\#(S\cap[0,k))$, they are the ordinary intervals in the earlier definition. Precisely $W=(N-k)P_N(k)+M(k)$, with $0\le M(k)\le k$. Also $W\ge k$ because $F_k(1)=k$. [Moree, Theorem 1](https://arxiv.org/abs/1308.3972)

Write $k=mp-nq$ with $0<m<q$ and $0\le n<p$. This representation follows by taking $m=[p^{-1}k]_q$ and using $0<k<q$. An integer $s$ has canonical coordinates $s=ip+jq$, $0\le i<q$. Its coefficient is $+1$ on the rectangle $0\le i<m,\ 0\le j<p-n$, and $-1$ on $m\le i<q,\ -n\le j<0$. Elsewhere it is zero. Indeed subtracting $k$ changes the level to $j+n-p$ when $i<m$, and to $j+n$ otherwise. Distinct column-level pairs give distinct integers. In particular
$$
 W=m(p-n)+(q-m)n .
$$
Lam and Leung describe the two rectangles for $k=1$. Translates of a two-generator semigroup occur in the Apéry-set formulas of Delgado and coauthors. We use their geometry to locate Fourier mass at arbitrary grid shifts. [Lam and Leung](https://doi.org/10.1080/00029890.1996.12004786) · [Delgado, Farrán, García-Sánchez and Llena](https://arxiv.org/abs/1306.2862)

Each nonempty rectangle has one long side. Its two side lengths, divided by the corresponding grid sizes $q,p$, sum to $1+k/N$ for the positive rectangle and $1-k/N$ for the negative one. Since $k/N\le 1/\sqrt N$, at least one normalized side is $\ge1/3$.

## A bound uniform in the grid shift

Use $\theta=(j+\delta)/N$, $j=0,\ldots,N-1$, $0\le\delta<1$. Since the degree is below $N$, the mean squared modulus on this grid equals $W$ by orthogonality, independently of $\delta$. The squared transform of one rectangle is a product of two squared geometric sums, one on the $q$-grid and one on the $p$-grid. Translation of its starting monomial changes only the phase. The two grid coordinates are independent under uniform $j$ by CRT.

For a side of length $L\le r$, set $D_L(t)=\sum_{v=0}^{L-1}\exp(2\pi i vt/r)$. On a shifted $r$-grid the sum of $|D_L|^2$ is $rL$. At circular distance $d>0$ from $r\mathbb Z$, $|D_L|\le r/(2d)$. Summing $1/d^2$ outside distance $A$ costs at most $4/(A-1)$ by summing both tails. For $L\ge r/3$ the fraction of this side's squared norm outside that neighborhood is at most $3/(A-1)$. Therefore at most that fraction of each rectangle's squared norm lies far from *both* prime lattices. The elementary inequality $|P-Q|^2\le2(|P|^2+|Q|^2)$ and the disjoint coefficient supports of the rectangles put at most $6W/(A-1)$ of the grid mean there.

A neighborhood of a common lattice point needs separate treatment because its gcd can equal $N$. Write $t=j+\delta$ centered modulo $N$. On $|t|\le A$, the quotient formula gives
$$
 |F_k(e^{2\pi i t/N})|
 =\left|\frac{\sin(\pi kt/N)\sin(\pi t)}
                 {\sin(\pi t/p)\sin(\pi t/q)}\right|
 \le\frac{\pi^2 k}{4}\min(1,1/|t|).
$$
Use continuity at zero. Here $|t|<p/2,q/2$ and $|\sin(\pi t/r)|\ge2|t|/r$. On every shifted grid the sum of $\min(1,|t|^{-2})$ is at most 8. Thus this neighborhood has at most $50 k^2/(NW)\le50 k/N$ of the normalized mass. Every remaining point near either lattice lies within $A$ of a multiple of just one prime. The rounded-index scan includes that integer, even with the stated angular error. Averaging the shifted-grid statements in $\delta$ proves the continuous version.

## Consequences for candidate estimators

Let $G$ be the event that the gcd scan succeeds, and $P$ the normalized energy distribution. For a proposal $Q$ dominating $P$, write $M_2=\int(dP/dQ)^2\,dQ$. Cauchy–Schwarz gives $Q(G)\ge P(G)^2/M_2$. Thus drawing from a public proposal with $M_2=(\log N)^{O(1)}$ and performing the scan already gives verified factors in expected polynomial bit time. The likelihood ratio and the polynomial itself are unnecessary for this extraction.

Under a uniform angle, the probability of $G$ is at most $(2A+5)(1/p+1/q)$ by counting the integers in the scan. This gives the claimed lower bound on relative second moment for fixed large $A$. There is also a direct failure statement for the ordinary average of independent exact samples. If $P(G^c)\le\epsilon$, the expected contribution of the unmarked samples to the sample mean is at most $\epsilon W$. By Markov's inequality an $m$-sample mean is below $W/2$ with probability at least $1-m\,Q(G)-2\epsilon$. For a fixed large radius and $m=o(p)$ along inputs with $p\to\infty$, underestimation has probability bounded away from zero.

This relative-error issue occurs at meaningful absolute densities. Let $K=\lfloor\sqrt N\rfloor$ and $e=p[p^{-1}]_q$. The centered representative $u$ of $e$ satisfies $N\mid u(u-1)\ne0$, so $\|e/N\|\ge(\sqrt N-1)/N$. The mean of $\exp(2\pi ike/N)$ over $1\le k\le K$ has magnitude at most $1/(2K\|e/N\|)<0.51$ after trial division through 4096. For $a=[ek]_N/N$, $2a(1-a)\ge\frac12\sin^2(\pi a)$ by concavity of cosine on $[0,\pi/2]$ and symmetry. The previous interval theorem gives $|W/N-2a(1-a)|\le4k/N$. These bounds imply that the mean $W/N$ exceeds $0.12$. Since $W\le N$, more than $1/16$ of these widths have $W/N\ge0.05$.

A positive quadrature using exact values at low-order roots also faces a size bound. At a root of order $2\le r\le R$ coprime to $N$, the two denominators in $F_k=(1-X^k)(1-X^N)/((1-X^p)(1-X^q))$ have magnitudes at least $4/r$. Hence $|F_k|^2/N\le R^4/(16N)$. At one the value is $k^2/N$. For widths $k=o(\sqrt N)$ and $R=(\log N)^{O(1)}$, every convex combination of these normalized values tends to zero. A proper gcd of $r$ with $N$ directly splits the input. Published formulas for values at roots of unity describe different combinations, including character sums and prime-power corrections. [Bzdęga, Herrera-Poyatos and Moree](https://arxiv.org/abs/1611.06783)

The generalized Fekete polynomial $\sum_{x<N}(\frac{x}{N})X^x$ was also screened as a possible importance weight. After division by $\sqrt N$ its samples on the $N$th roots have magnitude at most one by the primitive quadratic Gauss sum. Root-of-unity interpolation gives a uniform $O(\log N)$ bound between the roots, since the absolute interpolation weights are bounded by a harmonic sum. Its mean squared magnitude after normalization is $\varphi(N)/N$ by Parseval. Consequently the density proportional to its squared magnitude is at most $O(\log^2 N)$ times uniform, so it assigns only $O((1/p+1/q)\log^2 N)$ mass to the fixed-radius gcd event. This rules out that particular proposal on balanced inputs. The algebraic theory of generalized Fekete polynomials does supply genuine cyclotomic factors. [Mináč, Nguyen and Tân](https://arxiv.org/abs/2206.11778) · [Classical evaluator and bounds for nonlinear Jacobi scores](cyclotomic-fekete-probes.md) · [Earlier Jacobi Fourier paths](jacobi-fourier-paths.md)

## Direct checks and scope

Literal cyclotomic convolutions checked the rectangle signs, integer energy and shifted Parseval identity on 344 grids. Four larger inputs covered three widths and four shifts each. For $1009\cdot1013$, scanning five integers on each side of the grid index marked 2.163% of the indices and captured over 99.56% of the energy in every test. The smallest relative second moment there exceeded 20,752. The half-grid peak at width one gave a verified divisor by gcd. The checker used factors to construct reference polynomials. A public procedure for locating a peak, sampling the concentrated angles or summing their contributions collectively is still missing. [Checker using NumPy and SymPy](check_cyclotomic_energy_sampling.py) · [Companion factor-free calculation for local log differences](cyclotomic-local-log.md)
