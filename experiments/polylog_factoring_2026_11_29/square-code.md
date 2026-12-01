# Which small algebraic readings of the square polynomial are accessible?

For odd $n>1$, positive odd unit $c$, and $K_{n,c}$ from the [theta reflection](winding-square-prefix.md), form $J=K_{n,c}+K_{n,1}$ in $\mathbb F_2[X]/(X^n-1)$. Both an individual coefficient and an individual Fourier value of $J$ are computable from their indices in polynomial bit time. The full circulant rank suffices to factor. Over $\mathbb Z/n$ the folded polynomial also has explicitly computable low Taylor coefficients at $-1$. These two results identify what information survives in the small computations. [Implementation](square_code.py) · [Dense checks](check_square_code.py)

## The binary idempotent and its rank

Call $p\mid n$ selected if $(c/p)=-1$. For each $p^e\parallel n$ put $U_{p^j}=\sum_{v=0}^{p^j-1}X^{vn/p^j}$. Then
\[
J=\sum_{p\ {\rm selected}}\sum_{j=1}^e(1+U_{p^j}).
\]
To check the formula at $r=0$, scaling does not affect the roots of zero. At $r\ne0$ put $m=n/\gcd(n,r)$. If $m$ has two distinct prime divisors, each contributing half-root count is even. Two components have nonzero right sides, and each provides an even number of roots if solvable. If $m=p^t$, the other prime powers give odd numbers of roots of zero. At $p^e$ a solution requires $e-t=2u$ even. When it exists the local count is twice $p^u$. Scaling changes its half-parity precisely if $p$ is selected. The subgroup expression gives the same bit since exactly $e-t+1$ subgroup terms contain $r$. Prime-power detection, valuation and the Legendre symbol give a bit-polynomial coordinate algorithm.

At a primitive $n$th root $\zeta$ in characteristic two, $U_{p^j}(\zeta^k)$ is one if $p^j\mid k$ and zero otherwise. Thus
\[
J(\zeta^k)=\mathbf 1_{\left(\frac{c}{\,n/\gcd(n,k)\,}\right)=-1}.
\]
This is a Jacobi symbol. The spectrum is Boolean, so $J^2=J$ by separability. Multiplication by $J$ in the binary ring is a circulant with rank $\rho$ equal to the number of ones in its spectrum, also $n-\deg\gcd(J,X^n-1)$. Related composite-length cyclotomic codes and classical Fourier characterizations of linear complexity operate with explicit defining sets or period polynomials. Here the period length is exponential in the bit length $b$ of the supplied integer $n$. [Ding and Helleseth](https://cse.hkust.edu.hk/faculty/cding/JOURNALS/it992.pdf) · [Massey and Serconek](https://www.isiweb.ee.ethz.ch/papers/arch/mass-inspec-1996-2.pdf)

A CRT count gives the signed bias $n-2\rho$. Its factors are $p^e$ for unselected primes and, for selected primes,
\[
A_{p,e}=\sum_{j=0}^e(-1)^j\varphi(p^j)
       =\frac{2+(p-1)(-p)^e}{p+1}.
\]
The integer $A_{p,e}$ is odd, is $2\bmod p$, and has absolute value strictly below $p^e$. If the selection is nonempty and proper, $\gcd(n-2\rho,n)$ contains all unselected prime powers and is a proper divisor. Independent fair local Legendre signs make this event have probability at least $1/2$ as soon as $n$ has two prime divisors. Recursion and primality/prime-power checks give randomized polynomial-time factoring relative to exact rank queries.

Even if every query must use the original $n$, an expected $O(b)$ rank queries suffice for the whole factorization. Maintain a remaining product $R$ of full prime powers. If $R$ is a prime power, finish directly. Choose $d$ so $2\operatorname{bitlength}(R)\le m=2^d<4\operatorname{bitlength}(R)$ and choose $d$ independent uniform units. Each remaining prime gets an independent uniform signature $v_p$ of $d$ selection bits. For every binary vector $z$ query the product of the indicated units, represent $|n-2\rho|/n$ as a rational and divide out the known components' contributions. Call the result $T_z$. Each remaining selected prime contributes its weight $r_p=|A_{p,e}|/p^e$ when $z\cdot v_p=1$.

For every nonzero $w$ form $\prod_z T_z^{(-1)^{z\cdot w}}$ by a multiplicative Walsh transform. A weight with signature $w$ occurs to exponent $-m/2$. All others have exponent zero, by character orthogonality. For a singleton signature the reduced numerator is $p^{em/2}$, since $p\nmid A_{p,e}$. Its gcd with $R$ isolates $p^e$. Test each candidate gcd for being a prime power, and strip the full power of each verified prime. Coincidences cannot introduce a false prime. For each remaining prime the probability of a nonzero signature unique to it is at least $1-\omega(R)/m\ge1/2$, by the union bound. Hence the expected logarithm of the remaining product drops by at least half each round. Summing the conditional query budgets gives $O(b)$ expected total reads. Intermediate rational numerators and denominators have $O(mb)$ bits. All remaining work is polynomial in $b$ in expectation. Rejection sampling a unit is polynomial since the product $\prod_{p\mid n}(1-1/p)$ is at least $1/(\omega(n)+1)$.

## Taylor coefficients in the characteristic of the unknown modulus

Fix $1\le D<n$. A small prime factor from $\gcd(n,D!)$ is recoverable by checking the individual denominators. Otherwise $K_{n,c}(-1+t)$ can be computed modulo $(n,t^D)$ in polynomial time in $D+\log n+\log c$. Write $s=\log(1-t)$ and define Euler polynomials by $2e^{xz}/(1+e^z)=\sum_{k\ge0}E_k(x)z^k/k!$. The formula is
\[
K_{n,c}(-1+t)\equiv -c\sum_{h=0}^{D-1} E_{2h+1}(0)(cs)^h/h!\pmod{n,t^D}.
\]

First work over the rationals through degree $D$ before cancellation. Substitute $X=-e^s$ in the unreduced quotient. The denominator is $1-e^{ns}$. The numerator has constant coefficient zero and for $j\ge1$ its $s^j$ coefficient is $(c^j/j!)S_{2j}$ with $S_{2j}=\sum_{x=1}^{n-1}(-1)^xx^{2j}$. The identity $E_k(x+1)+E_k(x)=2x^k$ telescopes to $S_{2j}=E_{2j}(n)/2$, using $E_{2j}(0)=0$ for $j\ge1$. Expanding the polynomial in $n$ shows $S_{2j}/n\equiv j E_{2j-1}(0)\bmod n$. Its coefficients before reduction have only powers of two in the denominators, by the Euler recurrence. Now divide numerator and denominator by $ns$. The latter becomes $-1\bmod(n,s^D)$, and substitution of $s=\log(1-t)$ gives the stated expression. This order of operations avoids division by $n$ modulo $n$. Every factorial actually inverted has index at most $D$. Finally $1+X^n=1-(1-t)^n$ vanishes modulo $(n,t^D)$, so the unreduced quotient and its remainder have the same jet.

For $n=pq$ squarefree with both multiplicative orders $\operatorname{ord}_q(p)$ and $\operatorname{ord}_p(q)$ greater than $D$, every monic divisor of $X^n+1$ of degree at most $D$ over $\mathbb Z/n$ is $(X+1)^j$ for some $j\le D$. Indeed locally $X^n+1=(X^q+1)^p$ in characteristic $p$, and every other root after negating has order $q$ and extension degree $\operatorname{ord}_q(p)$. The same argument at $q$ and CRT prove the claim. Small orders make a genuine exception to this argument. The repository had already identified the cross-order restriction for low-dimensional matrix reductions. The formula above computes precisely the remaining Taylor data in the theta polynomial. [Earlier local matrix and order analysis](../polylog_factoring_2026_11_27/matrix-power-jets.md)

Independent dense checks compared 13,647 coordinate and 13,647 spectral values, 295 circulant ranks, and 919 valid jets. The spectral tests reduce the actual binary word modulo the appropriate cyclotomic polynomial. Rank tests use a binary polynomial gcd. The 165-bit original-modulus rank decoder recovered all three prime powers from 511 calls to a factor-assisted reference oracle. The accessible coordinates and jets do not supply an exact global rank algorithm.
