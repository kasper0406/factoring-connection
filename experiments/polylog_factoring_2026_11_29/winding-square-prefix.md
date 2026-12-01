# A theta derivative for the parity of modular squares

For odd $n$, let $B_n(c,L)$ be the parity of the number of $1\le x\le(n-1)/2$ with $1\le[cx^2]_n\le L$. Here $[\cdot]_n$ denotes the least nonnegative residue. An exact cancellation over all inputs has a first derivative whose coefficients retain this parity. Hiary's algorithm evaluates individual Fourier samples of that derivative in polynomial bit time to prescribed precision. The missing operation is to combine them into the required prefix or to evaluate the reduced polynomial at roots of small order. [Factoring reduction](../polylog_factoring_2026_11_28/half-square-prefix.md) · [Hiary](https://annals.math.princeton.edu/2011/174-2/p03)

## What survives reflection

Chamberland and Dilcher show that $\sum_{j=1}^{n}(-1)^{j+1}\lfloor\sqrt{jn}\rfloor=(n+1)/2$ for every odd $n$. Their reflection gives the following shifted identity for every $0\le L<n$.

$$\sum_{j=1}^{n}(-1)^{j+1}\lfloor\sqrt{jn+L}\rfloor
=\frac{n+1}{2}+\lfloor\sqrt L\rfloor.$$

Indeed, put $A_j=\lfloor\sqrt{jn+L}\rfloor-\lfloor\sqrt{jn}\rfloor$ for $0\le j<n$. Each $A_j$ counts $x$ with $jn<x^2\le jn+L$. The roots $x,n-x$ have the same residue and their strip indices differ by the odd integer $n-2x$. Thus $\sum_{j=0}^{n-1}(-1)^j A_j=0$. The shift at $j=n$ contributes zero and $A_0=\lfloor\sqrt L\rfloor$. Applying the published identity proves the formula. The reflection also gives the factor-bearing bit directly as $\sum_j j A_j\pmod2$, since exactly one member of each pair has an odd strip index. [Chamberland and Dilcher, Theorem 1.1](https://arxiv.org/pdf/2510.26291)

Take a positive odd representative of the unit coefficient $c$ and form

$$P_c(Z)=\sum_{x=1}^{n-1} Z^{cx^2},\qquad
K_c(Z)=\left(\frac{P_c(Z)}{1+Z^n}\right)\bmod(1+Z^n)$$

over the integers, using the remainder of degree below $n$. This division is exact. Pair $x$ with $n-x$ for $1\le x\le(n-1)/2$. If $cx^2=nj+r$, the two terms are $Z^r W^j(1+W^d)$ with $W=Z^n$ and $d=c(n-2x)$ positive odd. Dividing by $1+W$ and substituting $W=-1$ gives $(-1)^j d Z^r$. It follows coefficient by coefficient that $K_c\bmod2$ is the half-input square histogram. The sum of its coefficients at indices $1$ through $L$ gives $B_n(c,L)$ modulo two. Coefficient zero is excluded even when a nonzero input squares to zero.

At each of the $n$ distinct complex points $z^n=-1$ ordinary differentiation gives

$$K_c(z)=\frac{P_c'(z)}{nz^{n-1}}
=-\frac{c}{n}\sum_{x=1}^{n-1}x^2z^{cx^2}.$$

For example, $K_c(-1)=-c(n-1)/2$ exactly, by pairing consecutive odd and even squares in the sum. At general nodes the right side is a degree-two weighted truncated theta sum. For $c\le2n$, Hiary's Theorem 1.1 gives additive error $2^{-t}$ at cost polynomial in $\log n+t$, including the extra $O(\log n)$ guard bits from the weights and normalization. The identity removes the need to compute a quotient or a residue separately for each $x$ at those points. [Hiary, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n2-p03-p.pdf)

## A precise off-grid target and two limits on Fourier masks

For $n=pq$ a product of two distinct odd primes, suppose $c$ is a nonresidue only at $p$. Modulo two the normalized histogram is the polynomial

$$J(X)=K_c(X)+K_1(X)=\sum_{j=1}^{p-1}X^{jq}.$$

This is an equality in $\mathbb F_2[X]$ for the remainders just defined. At units both half-root counts are even. At nonzero multiples of $q$ changing the local Legendre sign complements the counts. At multiples of $p$ and at zero they agree. Let $\ell$ be a small odd prime coprime to $n$. Work in the ring $\mathbb F_2[X]/(1+X+\cdots+X^{\ell-1})$. Here $X$ has order $\ell$ and each $1+X^v$ for $\ell\nmid v$ is invertible. The geometric sum gives

$$(1+X^q)(1+J)=1+X^n.$$

Thus a reading of $J$ in this small ring recovers $q\bmod\ell$ by trying the $\ell-1$ candidate monomials. Use successive odd primes until their product exceeds $n$, testing their gcds with $n$ on the way. The prime number theorem bounds the largest required prime by $O(\log n)$ and CRT recovers $q$. This uses the small algebraic evaluations directly.

A sufficient analytic operation would be to approximate the degree-below-$n$ polynomial $K_c$ and its monic counterpart at all $\ell$ complex $\ell$-th roots to absolute error below $1/8$. The inverse Fourier transform gives the integer sums of coefficients in each residue class modulo $\ell$. Round, subtract and reduce modulo two. The total coefficient norm is $O(cn^2)$, so computing the transform and rounding need only polynomially many bits. Hiary gives samples at $z^n=-1$. At general $z$, direct division $P_c(z)/(1+z^n)$ evaluates the unreduced quotient. Polynomial remainder changes these off-grid values. Prior work in this repository treats other character polynomials at rational angles and derives small-order CRT from interval bits. The quantity here is the remainder of a differentiated, divided theta polynomial. [Rational cutoff decoder](rational-square-buckets.md) · [Earlier Fekete-polynomial evaluation](../polylog_factoring_2026_11_27/fekete-rational-points.md)

The direct off-grid substitution can fail even after taking many derivatives in characteristic two. Fix an odd prime $\ell\nmid n$, and request the Taylor data through degree $2^v-1$ at every primitive $\ell$-th root. This is reduction modulo $\Phi_\ell(X)^{2^v}$ in characteristic two. Put $m=2^v\ell$. Since $X^m=1$ in this ring, $X^{cx^2}$ is periodic in $x$ modulo $m$, and two whole periods sum to zero. Thus the unreduced numerator $P_c$ depends only on $n\bmod 2m$ and $c\bmod m$. Division by the invertible $1+X^n$ preserves that restriction. This covers all the indicated Hasse derivatives, including in characteristics where ordinary higher derivatives vanish.

For example $24523=137\cdot179$ and $31243=157\cdot199$ have 15 bits and both are $1003\bmod3360$. At $c=1,5$ their unreduced data agree through degree 15 at all primitive roots of orders $3,5,7$. For $c=5$ their correct normalized readings in $\mathbb F_2[X]/(1+X+X^2)$ differ, because the prime at which 5 is a square is respectively $179\equiv2$ and $199\equiv1\pmod3$.

More generally, for any prescribed menu with combined modulus $D=\operatorname{lcm}(30,\{2m_i\})$, choose a unit total class $T\equiv1\pmod3$, $T\equiv2\pmod5$ modulo $D$. Choose a unit $u\equiv1\pmod5$ in either of the two nonzero classes modulo three and take $q\equiv u$, $p\equiv T/u\pmod D$. Unit lifts exist by CRT. Quadratic reciprocity gives $(5/q)=1$, $(5/p)=-1$. Both products have the same total class and opposite order-three readings. For fixed $D$, the prime number theorem in progressions puts all four primes in $[P,1.1P]$ for sufficiently large $P=2^k$, so the two balanced products also have the same bit length. Siegel–Walfisz works uniformly for prescribed $D\le(\log P)^a$ for each fixed $a$. Under the usual Dirichlet GRH progression estimate the construction extends to $D\le P^{1/2-\delta}$ for fixed $\delta>0$, since $P/\varphi(D)$ then dominates $O(\sqrt P\log^2(PD))$. This quantifies the restriction of data from these unreduced small-order evaluations. It puts no limitation on other calculations with the full integer $n$. [Walfisz](https://doi.org/10.1007/BF01218882) · [Lee, prime number theorem in progressions under Dirichlet GRH](https://arxiv.org/abs/2301.13457) · [Repository review of the Dirichlet zero theorem](../polylog_factoring_2026_11_27/rh-multiplicity-transfer.md)

Two elementary checks delimit direct linear combinations of the accessible samples.

* If the combined weights $w(r)$ are rational on every residue, $v(r)=(-1)^r w(r)$ takes rational values on the cyclic group. Multiplying by $(-1)^r$ turns the $n$ antiperiodic frequencies into the ordinary $n$ frequencies. Every nonzero Fourier coefficient of $v$ brings its entire Galois orbit, since automorphisms act on the roots of unity and fix each $v(r)$. On $n=pq$ every nonconstant orbit has at least $\min(p-1,q-1)$ elements. Thus fewer samples permit only $w(r)=a(-1)^r$. Such integer weights have the same parity at every residue. The cyclic Galois-orbit principle is classical. [So, integral circulant graphs](https://doi.org/10.1016/j.disc.2005.11.006)
* For the literal mask $1\le r\le L$, $0<L<n$, the normalized antiperiodic coefficient at $z^n=-1$ has magnitude $|1-z^L|/(n|1-z|)$. The mean of $|1-z^L|^2$ over these nodes is two, by orthogonality. At least $n/3$ nodes have $|1-z^L|\ge1$, each giving magnitude at least $1/(2n)$. Any approximation supported on at most $n/6$ nodes therefore has root-mean-square error at least $1/\sqrt{24n}$ by Parseval. This excludes approximating the full mask to uniform error $o(n^{-1/2})$ this way. Both estimates leave open calculations using relations among the actual coefficients $K_c(r)$, nonlinear evaluation, or a guarantee confined to particular cutoffs.

## Can one square-root count predict the missing parity?

On the same tagged semiprime the target sign is $(-1)^{\lfloor L/q\rfloor}$. Before the first wrap the square count equals $\lfloor\sqrt L\rfloor$, exactly computable by one integer square root. More generally a single complete strip gives a predictor of the shape $(-1)^{\lfloor\sqrt{A+L}\rfloor}$ up to a fixed sign, for $A=jn$. For balanced inputs, say $q/2<p<2q$, every shift $A\ge0$ satisfies

$$\left|\frac1n\sum_{L=0}^{n-1}
(-1)^{\lfloor\sqrt{A+L}\rfloor+\lfloor L/q\rfloor}\right|
=O(n^{-1/4}).$$

Let $T(u)=\sum_{0\le L<u}(-1)^{\lfloor L/q\rfloor}$ for nonnegative integers $u$ and extend it periodically to all integers. It is the triangular function with $T(u)=\min(r,2q-r)$ for $r=[u]_{2q}$. Grouping by $x=\lfloor\sqrt{A+L}\rfloor$ and summing by parts leaves at most two endpoint terms of size $O(q)$ and an alternating sum of $2T(x^2-A)$ on an interval of length at most $\sqrt n+1$. The normalized Fourier coefficients of $T$ are $q/2$ at zero, zero at nonzero even $h$, and

$$-\frac1{2q\sin^2(\pi h/(2q))}$$

at odd $h\bmod 2q$. These follow by transforming its periodic second difference, which has masses $2,-2$ at $0,q$. The absolute sum of its odd coefficients equals $q/2$ by evaluating at zero. At an odd $h$, writing $e(t)=\exp(2\pi i t)$,

$$(-1)^x e(hx^2/(2q))=e\big(h((q+1)/2)x^2/q\big).$$

For $h\ne q$ Korolev's incomplete Gaussian-sum bound gives $O(\sqrt q)$ on this interval. It follows by periodicity and taking differences of prefix sums, since its length is $O(q)$. The shift $A$ contributes only a phase. The exceptional $h=q$ has coefficient of magnitude $1/(2q)$ and the constant Fourier term multiplies an alternating sum of magnitude at most one. The total is $O(q^{3/2})$ before normalization. This proves the claim. The prior Fourier factoring reduction needs inverse-polynomial-in-$\log n$ advantage. A single such predictor, even with the better choice of sign or a randomized mixture of these predictors, misses that threshold. The next bound treats Boolean combinations with a common shift. [Korolev, corollary on p. 62 of the Russian text](https://doi.org/10.1134/S008154381506005X) · [Previous predictor reduction](../polylog_factoring_2026_11_28/half-square-prefix.md)

The exponent is sharp along balanced semiprimes. Let $S(M,q)$ be the unnormalized sum with $A=0$ and $0\le L<M$, and let $\chi$ denote the Legendre symbol modulo the odd prime $q$. There is an exact calibration at the square endpoint:

$$S(q^2,q)=
\begin{cases}
1,&q\equiv3\pmod4,\\
1+\dfrac{8q^{3/2}}{\pi^2}\big(\chi(2)-\tfrac14\big)L(2,\chi),
 &q\equiv1\pmod4 .
\end{cases}$$

Indeed the exact summation by parts is $q-2\sum_{x=0}^{q-1}(-1)^xT(x^2)$. The constant Fourier mode cancels $q$ and $h=q$ contributes one. The other modes are complete Gauss sums with multiplier $h/2\bmod q$. For $q\equiv3\pmod4$ the terms at $h,-h$ cancel. For $q\equiv1\pmod4$ the Gauss sum is $\chi(2)\chi(h)\sqrt q$. Expanding the squared cosecant by $\pi^2\csc^2(\pi t)=\sum_{j\in\mathbb Z}(t+j)^{-2}$ gives the sum over odd positive and negative integers of $\chi(m)/m^2$, hence the displayed factor with its Euler factor at two removed. Equivalently the excess over one is $(8\chi(2)-2)\sum_{a=1}^{q-1}\chi(a)a^2/q$. This last form follows from the Fourier series of the second Bernoulli polynomial and $\sum\chi(a)=\sum a\chi(a)=0$ for an even nonprincipal character. [Quadratic Gauss evaluation](https://dms.umontreal.ca/~revealed/Appendix14A.pdf) · [Cosecant partial fractions](https://dlmf.nist.gov/4.22) · [Bernoulli Fourier series](https://dlmf.nist.gov/24.8)

The Euler product bounds $L(2,\chi)$ above and below by absolute positive constants. There are arbitrarily large primes $q\equiv1\pmod4$ followed by another such prime $p$ with $p-q=O(\log q)$, by the mean gap from the prime number theorem in this fixed progression on dyadic intervals. Changing $q^2$ to $pq$ alters the sum by at most $q|p-q|=o(q^{3/2})$. The resulting normalized absolute correlation is $\Theta(n^{-1/4})$ on these distinct-prime examples. This is unconditional and needs no zero hypothesis.

## Combining square-root parities at the same shift

The preceding obstruction extends to arbitrary Boolean combinations of readings from a common shifted strip. Suppose $q/2<p<2q$, $n=pq$, $0\le A\le n^3$, and $1\le c_i<n$ are units. Set $b_i(L)=\lfloor\sqrt{(A+L)/c_i}\rfloor\bmod2$ for $0\le L<n$. For every function $H$ from $d$ bits to $\{-1,1\}$, even one chosen for the particular $n,p,q,A,c_i$, there is an absolute $C$ for which

$$
\left|\frac1n\sum_{L=0}^{n-1}(-1)^{\lfloor L/q\rfloor}
H(b_1(L),\ldots,b_d(L))\right|
\le n^{-1/4}(C\log(2n))^{d+1},\qquad d\ge1.
$$

In particular a fixed number of readings has power-saving correlation. So does any $d\le (1/8)\log n/\log\log n$ for large $n$, with bound $n^{-1/8+o(1)}$. Taking $A=0,d=2$ includes the XOR of the coefficient-one and scaled first-strip counts. The Boolean rule receives only the indicated bits. Separate shifts or a rule that takes the full cutoff as extra input are outside the statement.

To prove it, expand $H$ in sign products on the Boolean cube. Its normalized Walsh coefficients have squared norm one and absolute sum at most $2^{d/2}$. For any product $F$ of $s\le d$ coordinate signs, sum by parts against the differences of $T(L)-q/2$. This leaves $O(q)$ at the endpoints and a sum of the jumps of $F$ weighted by $T(L)-q/2$. Subtracting the mean here removes the zero Fourier mode before expanding any jumps. The empty sign product has correlation $q/n$.

At a jump of coordinate $j$ one has $L=c_j x^2-A$ for a positive integer $x$ in an interval of length at most $\sqrt n+1$. Telescope the product difference one coordinate at a time, taking earlier coordinates on the right of the jump and later coordinates on the left. This works also for coincident jumps. The jumping coordinate contributes $2(-1)^x$. Each other factor becomes one of the signs
$$(-1)^{\lfloor\alpha x\rfloor},\qquad (-1)^{\lceil\alpha x\rceil-1},\qquad
\alpha=\sqrt{c_j/c_i}.$$

On the indicated integers, each of these signs is an exact linear combination of linear phases $e(\beta x)$ of total coefficient magnitude $O(\log(2n))$. Here are the uniform precision and endpoint details. We have $1\le x\le\sqrt{n^3+n}$. If $x\alpha$ is nonintegral, its distance from the nearest integer $k$ is
$$\frac{|c_jx^2-c_i k^2|}{c_i(x\alpha+k)}\gg n^{-2},$$
since $c_jx^2=A+L\le n^3+n$ and $c_i<n$. For the right limit round $\alpha$ upward to denominator $D=\lceil100n^4\rceil$. For the left limit round strictly downward, by at most $1/D$. These one-sided approximations preserve the required floors, including at exact integer ties for positive $x$. The sign of $\lfloor u/D\rfloor$ is a square wave on $\mathbb Z/(2D)$. Its normalized Fourier coefficients have absolute sum $O(\log(2D))$, by the geometric-series estimate $O(1/\min(h,2D-h))$ at nonzero modes. Substituting the rounded numerator times $x$ gives the claimed representation. Multiplication across $s-1$ other coordinates costs at most $(C_0\log(2n))^{s-1}$ in absolute coefficient sum.

For each odd mode $h$ of the triangle other than $q$, the remaining inner sum has the form
$$\sum_{x\in I} e\big(a x^2/q+\beta x\big),\qquad
a\equiv h c_j/2\pmod q,\quad a\ne0.$$
Here $(-1)^x$ and the conversion from denominator $2q$ merely alter the linear frequency, since $x^2\equiv x\pmod2$. Uniformly in real $\beta$ and $|I|=O(q)$ this sum is $O(\sqrt q\log(2q))$. Split into intervals of length at most $q$ and Fourier-expand $e(ax^2/q)$ on $\mathbb Z/q$. Its coefficients all have magnitude $q^{-1/2}$. The absolute sum of the $q$ geometric progressions over $I$ is $O(q\log(2q))$, by their $1/q$-spaced frequencies and the trivial cap $q$. The exceptional mode $h=q$ has weight $1/(2q)$ and can be bounded directly before expanding the other signs. The triangle has total nonconstant coefficient magnitude $q/2$. Summing the $s$ possible jumping coordinates gives $O(q+s q^{3/2}\log(2q)(C_0\log(2n))^{s-1})$. Divide by $n$ and absorb the Walsh norm and the factor $s$ into the stated bound.

Banks and Shparlinski studied multiplicative character sums on Beatty sequences. The linear floor signs here arise by conditioning on a square-root jump. Finite rational approximation works uniformly even for rational slopes and coincident jumps, and the remaining exponential sums have quadratic phase. The checker independently compares every truth-table bucket against literal enumeration on 160 small parameter sets, including repeated coefficients. For $A=n$ and coefficients $(1,2,3,4)$ the optimal truth-table correlation at $n=65537\cdot65539$ was $24312327/4295229443$, about $0.00566$. [Banks and Shparlinski](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/nonresidues-and-primitive-roots-in-beatty-sequences/FB328032179785249E3784FA5401C520) · [Checks](check_tangent_square_prefix.py)

## Verification and literature boundary

The checker verifies the shifted identity and winding derivative at all 2,600 cutoffs on odd moduli from 3 to 101. It checks 2,600 theta samples exactly in finite fields, extracts the correct hidden residue from 336 small-order histograms, and verifies the integer form of the aligned correlation at all 302 odd primes below 2,000. For $p=103,q=101$ the one-strip numerator is $-759$ over 10,403 cutoffs. At $p=10009,q=10007$ it is one over 100,160,063. The large numerical correlations use a sum over square-root runs and were independently checked against a literal cutoff scan on 180 seeded small windows. [Checker](check_tangent_square_prefix.py) · [Command and factorization fixtures](tangent-square-prefix.md)

The project had previously cited a different Chamberland–Dilcher sum for prime moduli in its floor-sum audit. Their later alternating identity is the direct antecedent for the reflection above. Hiary's theorem supplies the individual differentiated samples. The obstruction now has a precise location even there, at evaluation after polynomial remainder. Another recent comparison is Shunia's deterministic polynomial-time reduction from factoring to abundance decisions, which recovers divisor sums of consecutive powers. That uses a separate decision oracle. No complexity improvement for the global modular-square evaluator follows from either reduction. [Earlier audit](../../notes/analytic_results.md) · [Chamberland and Dilcher](https://arxiv.org/abs/2510.26291) · [Shunia, November 25 preprint](https://arxiv.org/abs/2611.34242)
