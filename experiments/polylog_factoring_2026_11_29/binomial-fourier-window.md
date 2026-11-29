# A public window of binomial coefficients with the same factor

Let $N=pq$ with distinct odd primes $p<q<2p$, $B=\lfloor\sqrt N\rfloor$ and $W=\lfloor\sqrt B\rfloor$. One Fermat step either factors $N$ or certifies that **every** coefficient $\binom{2B}{k}$ with $|k-B|\le W$ has gcd $q$ with $N$. One random evaluation of the binomial sum restricted to this public window also suffices with high probability. A classical evaluator for that sum in time polynomial in $\log N$ remains open. The repository previously established the exact middle coefficient and tested unweighted periodic sums of the row. [Middle-coefficient result](../../notes/direct_split_poly.md#a-single-central-coefficient-that-factors-every-balanced-input)

## Why the window survives

Over the two prime fields the binomial theorem gives

$$
(1+x)^{2B}=(1+x^p)^2(1+x)^{2B-2p}\pmod p,
\qquad
(1+x)^{2B}=(1+x^q)(1+x)^{2B-q}\pmod q.
$$

Here $0\le 2B-2p<p-1$ since $q\le 2p-1$ and $\sqrt{p(2p-1)}<(3p-1)/2$. The nonzero coefficients modulo $p$ include the entire interval $[p,2B-p]$. Every coefficient strictly between $2B-q$ and $q$ vanishes modulo $q$. Since $(p+q)/2\ge B+1$, this zero interval contains $[p,2B-p]$ and both adjacent indices. At those adjacent indices the coefficients also vanish modulo $p$. This gives the exact maximal consecutive run containing the middle with gcd $q$. The underlying digit argument is Lucas' theorem. [Rowland on Lucas' and Fine's formulas](https://ericrowland.github.io/papers/The_number_of_nonzero_binomial_coefficients_modulo_p%5Ealpha.pdf)

The first Fermat step tests whether $(B+1)^2-N$ is a square. If $B-p<W$, then $\sqrt N-p<W$ and

$$
0<\frac{p+q}{2}-\sqrt N=\frac{(\sqrt N-p)^2}{2p}<\frac{W^2}{2p}\le\frac{B}{2p}<1.
$$

The integer midpoint is then $B+1$, and that test splits $N$. A failed test therefore certifies $B-W\ge p$ without knowing $p$. More generally a desired half-width $w\le B$ can be certified or a factor found by testing the first $\max(1,\lceil w^2/B\rceil)$ Fermat centers, using the same inequality when $B-p<w$.

For a uniformly random $t\bmod N$, define

$$
S(t)=\sum_{j=0}^{2W}\binom{2B}{B-W+j}t^j\pmod N.
$$

After the failed Fermat test this polynomial is identically zero modulo $q$. Its constant coefficient is nonzero modulo $p$, so the probability that $\gcd(S(t),N)=q$ is at least $1-2W/p=1-O(N^{-1/4})$. One may use any one coefficient of the window instead if it is cheaper. For a fair binomial random variable with $2B$ trials, the same window contains more than half the probability mass by the variance bound $B/[2(W+1)^2]<1/2$. Thus the certified window retains a substantial part of the normalized row as well.

Weighted partial binomial sums have incomplete-beta representations. At $t=1$, direct recovery by rounding a normalized probability multiplied by $4^B$ requires absolute probability error below $1/(2\cdot 4^B)$. The adjacent-term ratio $(2B-k)/(k+1)$ has both numerator and denominator coprime to $N$ for $p\le k<2B-p$. Normalizing the first weight to 1 removes the common factor from every term. Recovering the arithmetic scale of a window sum by a faster evaluation remains necessary for this recurrence. [DLMF §8.17](https://dlmf.nist.gov/8.17)

## What a short Fourier sum can isolate

A linear combination of $d$ evaluations of the row polynomial gives weights $w(k)=\sum_{i=1}^d c_i z_i^k$ on coefficient $k$. Work over the algebraic closure of the hidden field $\mathbb F_q$, and combine equal nonzero nodes. To kill every coefficient outside the window *term by term*, the weights must vanish at least at $k=0,\ldots,2B-q$, where every binomial coefficient is nonzero modulo $q$. For distinct nonzero nodes the first $d$ equations form an invertible Vandermonde matrix. Consequently a weight sequence that is nonzero modulo $q$ needs

$$
d\ge 2B-q+2\ge (2-\sqrt2)B-O(1).
$$

This covers arbitrarily chosen nodes and coefficients in that model. Cancellation between different surviving terms is a separate possibility. For ordinary unshifted, equally spaced complex samples the middle coefficient instead gains two positive alias terms for each pair of offsets $\pm jd$ within the row. Changing the circle radius $R>0$ replaces their common weight 2 by $R^{jd}+R^{-jd}\ge2$. Thus rounding that raw quadrature to the exact integer already needs $d>B$. [Trefethen and Weideman on trapezoidal aliasing](https://doi.org/10.1137/130932132)

## Exact cancellation for a weighted parity sum

Take the coefficient of $x^{B\bmod 2}$ in $(1+x)^{2B}\bmod(x^2-t,N)$, for a uniform unit $t\bmod N$. Squaring pairs of coefficients takes $O(\log N)$ modular operations. This permits cancellation and includes nonsquare twists. Deng and Pan studied factoring with related weighted sums in residue classes using the row indexed by $N$. Their existence and size bounds for a successful class modulus do not give a polylogarithmic evaluator for our central window. Sun and Tauraso give period congruences for weighted residue-class sums. [Deng and Pan](https://math.colgate.edu/~integers/q42/q42.pdf) · [Sun and Tauraso](https://arxiv.org/abs/math/0502187)

For a hidden prime $s\mid N$, the case $t=1\pmod s$ gives the unit $2^{2B-1}$. Otherwise take $y^2=t$ in $\mathbb F_{s^2}$ and let $u=(1+y)/(1-y)$. Adding or subtracting the row evaluations at $y,-y$ proves that the weighted sum vanishes exactly when

$$
u^{2B}=(-1)^{B+1}.
$$

For square $t$, $u$ lies in the multiplicative group of order $s-1$. For nonsquare $t$, $y^s=-y$ and $u$ lies in the norm-one group of order $s+1$. Conversely $y=(u-1)/(u+1)$ gives a valid twist from either group after removing $u=\pm1$, and $u,u^{-1}$ give the same twist. These are the group orders underlying classical Lucas factoring methods. [Williams](https://doi.org/10.1090/S0025-5718-1982-0658227-7)

In either group of order $m=s\pm1$ put $g=\gcd(2B,m)$. Its contribution to the number of local zero twists is $(g-2)/2$ for odd $B$. For even $B$ it is $g/2$ if $m/g$ is even and zero otherwise. This counts every zero exactly once across the two groups. If the resulting local fractions are $a_p,a_q$, CRT gives proper-gcd probability $a_p+a_q-2a_pa_q$.

On a uniform pair of distinct primes in $[X,2X]$ the average proper-gcd probability for one uniform unit twist is at most $X^{-1+o(1)}$. To see this, fix either prime $s$. Each possible $B$ arises from $O(1)$ partners since the integer partners $v$ satisfy $B^2/s\le v<(B+1)^2/s$ in an interval of bounded length. Summing over all possible integer $B\le 2X$ bounds the sum of $\gcd(2B,m)$ by $O(X\tau(m))$, using $\gcd(2B,m)\le2\gcd(B,m)$ and the totient divisor sum. There are order $X/\log X$ prime partners, $s\asymp X$, and $\tau(s\pm1)=X^{o(1)}$. A union bound gives the same exponent for polylogarithmically many uniform twists. Larger filters, input-designed twists and different readouts are outside this estimate.

The exact checks covered 307 balanced prime pairs. The first Fermat step split 119 and the public window worked on all 188 others. The checks verified 10,113 coefficients in the full central runs and the local root counts against 55,500 unit twists. On $503\cdot937$, the public indices 660 through 712 all give gcd 937. The checks use integer binomial coefficients as an oracle. [Reproduction script](check_binomial_fourier_window.py)
