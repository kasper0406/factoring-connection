# The Katz derivative witnesses at the single public index N

The [Lean inventory](../lean-factoring-inventory.md) packages all powers of a local coordinate into one rational function. At the single public derivative order $N=pq$, $p<q$, its **polynomial degree in the package parameter is exactly the hidden $p$ whenever the curve is ordinary at $q$**. Separately, a tridiagonal determinant evaluates the actual package at a fixed parameter in quasi-linear time in the derivative order. At order 8,192 it took 0.092 seconds versus 4.91 seconds for direct quotient differentiation in the same modular-polynomial library. Degree extraction from a succinct representation and sublinear scalar evaluation remain open for this elliptic observable.

## What the public index reveals

Let $D$ be an invariant derivation on a smooth elliptic curve over a residue field of odd prime characteristic $s$. At a point $P$ choose a regular local coordinate $v$ with $v(P)=0$ and $Dv(P)$ a unit. For $n>0$, the package is the polynomial

$$
 W_n(T)=\left.D^n(1-Tv)^{-1}\right|_P=\sum_{i=0}^n T^i D^n(v^i)(P).
$$

In characteristic $s$ we have $D^s=H_sD$ with $H_s$ the Hasse invariant for this derivation. For $n\ge s$ all coefficients vanish at a supersingular prime. At an ordinary prime put $j=1+((n-1)\bmod(s-1))$. Then $W_n=H_s^{(n-j)/(s-1)}W_j$. The polynomial $W_j$ has degree exactly $j$ and leading coefficient $j!(Dv(P))^j$, by the product rule. These are integral derivatives, so no factorial has to be inverted. The [earlier CM reduction](../cm-derivative-value.md) explains the restricted-power identity. For the link to the Lean sharpness theorems, see [Katz's local existence bound](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/src/New/Derivatives/Sharpness/OneCurve.lean#L330) and the [monomial witness](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/src/New/Derivatives/Sharpness/OneCurve.lean#L165).

Now take $n=N=pq$, with distinct odd primes $p<q$, and common public good curve, point and coordinate. Modulo $q$, the ordinary exponent reduces to $j=p$. Modulo $p$ it reduces to $1+((q-1)\bmod(p-1))\le p-1$. This gives:

| Reduction of the curve | Degree over $\mathbb Z/N\mathbb Z$ | gcd of leading coefficient with $N$ |
|---|---:|---:|
| Ordinary at $q$, either behavior at $p$ | $p$ | $p$ |
| Supersingular at $q$, ordinary at $p$ | $1+((q-1)\bmod(p-1))$ | $q$ |
| Supersingular at both | Zero polynomial | No leading coefficient |

The first row works even when the curve is ordinary at **both** primes. For the public curve $v^2=4x^3-3x^2-8x-4$, $P=(x,v)=(2,0)$, and $N=253$, both reductions are ordinary. The program obtained degree 11 and leading coefficient 22, yielding $\gcd(253,22)=11$. It constructed the coefficients from 253 alone. For both ordinary reductions, a scalar evaluation at $T$ can be nonzero on both sides. The degree result itself requires information about the whole polynomial.

### The multiplicative-group control and prior project work

On the multiplicative group put $D=x\,d/dx$, $P=1$, $v=x-1$. Then $D^s=D$ in every characteristic $s$ and $Dv(1)=1$. Here $W_n(T)=\sum_i i!\,S(n,i)T^i$ is the geometric or Fubini polynomial, with $S(n,i)$ a Stirling number of the second kind. The same degree formula gives the least prime factor at index $pq$ for every distinct odd semiprime. Equivalently its $i$th coefficient is the $i$th finite difference of $x^n$ at 0. Over a hidden prime the function $x^n$ agrees with $x^j$. Beyond degree $j$ all differences vanish and the $j$th is $j!$. This multiplicative special case recovers the endpoint of the **existing** Track BD finite-difference window. Zeros can occur inside that window, so bisection on one coefficient being zero is invalid. Reliable access to the last nonzero coefficient is itself enough to factor. [Track BD, Proposition D3](../../../notes/trackBD_analysis.md) · [Prior work on finite-characteristic periodicities](https://www2.math.upenn.edu/~wilf/website/periodicities.pdf)

## A faster scalar evaluator

The following construction works over any commutative ring with 2 invertible at a public two-torsion point. Write $z=x-x(P)$ and use $v^2=F(z)=f_1z+f_2z^2+f_3z^3$ with $Dz=v$ and $Dv=F'/2$. This includes the discriminant $-7$ example above, with $(f_1,f_2,f_3)=(28,21,4)$. Let $t$ be a value of the public parameter. The initial series $g=(1-t^2 F)^{-1}$ has constant term 1 and its next coefficients cost three scalar products each. The identity $(1-tv)^{-1}=(1+tv)g$ splits the calculation by parity. For $n=2k+e$, $e=0,1$, use the operator

$$
 J_e=F\,\partial_z^2+\frac{1+2e}{2}F'\,\partial_z+\frac e2F'' .
$$

Indeed $D^2(v^e A)=v^e J_e A$. The required answer is $(J_0^kg)(0)$ for even order and $t f_1(J_1^kg)(0)/2$ for odd order. In the monomial basis the entry from column $j$ to row $j+\ell-2$ is $f_\ell[j(j-1)+(1+2e)\ell j/2+e\ell(\ell-1)/2]$. The matrix is tridiagonal. A path ending at 0 after $k$ steps cannot visit height greater than $k$. Restrict to indices $0,\ldots,k$ and let $r=k+1$.

Use an independent series variable $S$. For tails $i,\ldots,r-1$ put $K_i=\det(I-SJ_{e,[i,r)})$, and let $B_i$ be the numerator of the first entry of $(I-SJ_{e,[i,r)})^{-1}(g_i,\ldots,g_{r-1})^\mathsf T$, with denominator $K_i$. Cofactor expansion yields

$$
\begin{aligned}
K_i&=(1-SJ_{ii})K_{i+1}-S^2 J_{i,i+1}J_{i+1,i}K_{i+2},\\
B_i&=g_iK_{i+1}+S J_{i,i+1}B_{i+1}.
\end{aligned}
$$

The boundary values are $K_r=1$, $K_{r+1}=B_r=0$. A balanced product of $3\times3$ matrices of degree at most two in $S$ gives $K_0,B_0$ in $O(M(k)\log(2+k))$ operations, with $M(k)$ the cost of polynomial multiplication. The answer uses $[S^k]B_0/K_0$ and the parity factor above. All operations work modulo an unfactored odd integer, also for nonunit parameters and repeated prime factors. This adapts the [earlier polynomial-coordinate determinant evaluator](../elliptic-determinants.md), retaining the new inhomogeneous numerator to handle the rational package. At $n=N$ the bound is still quasi-linear in $N$.

## Which repeated-squaring shortcut is excluded?

Over a field of good characteristic $s$, keep $T$ symbolic and include $W_0=1$. The minimal **constant-coefficient linear recurrence valid from the start over the field of rational functions in $T$ has order exactly $s$**, with either reduction type. The identity $W_{k+s}=H_s W_{k+1}$ gives the upper bound. For a lower bound consider the $s$ by $s$ Hankel determinant with entries $W_{i+j}(T)$ for $0\le i,j<s$. Every entry has degree at most $s-1$. Those with $i+j<s-1$ have smaller degree. The reverse permutation contributes a term of degree $s(s-1)$ and leading coefficient
$$(-1)^{s(s-1)/2}\big[(s-1)!(Dv(P))^{s-1}\big]^s\ne0.$$
Every other permutation uses an entry with $i+j<s-1$, since the sum of $i+j$ along a permutation equals $s(s-1)$. Hence no other term can cancel that coefficient. The Hankel determinant is nonzero. The same proof gives full rank at a randomly chosen $T$ in $\mathbb F_{s^3}$ with probability at least $1-s(s-1)/s^3$, for data defined over $\mathbb F_s$. This is a restriction on exponentiating a small fixed linear system to generate the full sequence. The single public index $n=N$ and nonlinear additions remain outside the bound. Fast coefficient extraction from fixed-width linear recurrences is standard. [Bostan and Mori](https://specfun.inria.fr/bostan/BoMo21.pdf)

## Reproduction

Run both scripts from this folder with python-flint installed.

```sh
python derivative_package.py --bench
python derivative_single_index.py
```

[The scalar evaluator](derivative_package.py) matched independent quotient differentiation on 378 cases, then reproduced the order-110 result for all 55 parameters in the previous inventory. With $N=1{,}000{,}003\cdot1{,}000{,}033$, $t=7$, and the same public curve, representative timings for orders 1,024, 4,096, 8,192 were respectively 0.090, 1.187, 4.914 seconds directly and 0.0095, 0.0418, 0.0917 seconds with continuants. These are times for this specific evaluator at two-torsion.

[The degree check](derivative_single_index.py) confirmed the Fubini degree claim on all 36 pairs of distinct odd primes below 30 and the three elliptic cases on the 28 pairs with $7\nmid N$. The latter include three both-ordinary pairs, fifteen with different reduction types and ten supersingular at both. Public dense elliptic polynomials also matched the scalar continuant at three parameter values each. Exact polynomial determinants over five residue fields verified the stated Hankel degrees and leading coefficients.
