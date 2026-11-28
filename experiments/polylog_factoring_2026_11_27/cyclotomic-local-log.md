# Local logarithmic differences of a binary cyclotomic polynomial

At the half-grid set $f_N(x)=\log|\Phi_N(\exp(2\pi i x/N))|$ for $x\in\mathbb Z+1/2$. The values are finite. Write $\Delta f(x)=f(x+1)-f(x)$. For $N=pq$ with distinct odd primes, two precision statements hold.

- Given $N,j,b$, one can compute $\Delta^{b+3} f_N(j+1/2)$ to absolute error $2^{-b}$ in deterministic polynomial time in $\log N+b$, for integer $b\ge1$ and $j$ reduced modulo $N$. The algorithm scans $O(b)$ gcds. Whenever these reveal no divisor, a single public polynomial gives the answer to the stated precision.
- One reading of the fixed second difference $\Delta^2 f_N(-1/2)$ to absolute error $N^{-3/2}$ splits every such $N$ in deterministic polynomial bit time. The reverse calculation uses the two factors. The first algorithm increases the order with the requested precision. Its precision guarantee at that increasing order does not supply this fixed-order reading.

These results test whether repeated arithmetic differencing can retain the needed local information. The growing-order evaluator takes the unfactored input. No polynomial-bit evaluator was found for the fixed second difference at factor-recovery precision. [Checker](check_cyclotomic_local_log.py) · [Starting interval statistic](cyclotomic-interval-density.md)

## A growing-order evaluator from the index alone

Let $\ell_r(x)=\log|2\sin(\pi x/r)|$. Each primitive root of unity contributes $\ell_N(x-a)$ to $f_N(x)$ for one residue $a$ coprime to $N$. Compare with the public polynomial $\Psi_N(X)=(X^N-1)/(X-1)$. Its roots include every nonzero residue, and its half-grid log magnitude is $\log 2-\ell_N(x)$. The extra roots are exactly the nonzero nonunits.

Take $d=b+3$, $R=4d+1$, and $I=[j+1/2,j+d+1/2]$. Check the gcd with $N$ of every integer within $R$ of this interval, wrapping modulo $N$. A proper gcd supplies the factors, in which case use the usual formula
$$
 f_N(x)=\log 2+\ell_N(x)-\ell_p(x)-\ell_q(x)
$$
on the half-grid. Otherwise use the $d$th difference of $-\ell_N(x)$. Here is an absolute bound on the error of this second calculation.

For $d\ge2$, differentiation of the convergent paired partial fractions of cotangent gives
$$
 |\ell_N^{(d)}(y)|\le(d-1)!\sum_{h\in\mathbb Z}|y-hN|^{-d}.
$$
For each extra root $a$ its singularities $a+hN$ are at distance greater than $R$ from $I$. Repeated use of the fundamental theorem of calculus expresses $\Delta^d\ell_N(x-a)$ as the integral of the $d$th derivative over $d$ independent increments in $[0,1]$. At any point of the stencil interval, summing over the remote poles is bounded by summing the two integer tails. Their sum is at most $2(R-1)^{1-d}/(d-1)$. Thus the total error is at most
$$
 2(d-2)!(R-1)^{1-d}<2^{-b-2}.
$$
If the stencil covers the circle, checking it takes $O(b)$ operations and finds a divisor.

The computation involves $d+1$ logs and signed binomial coefficients of total absolute weight $2^d$. Give each log absolute error below $2^{-b-d-6}$ before combining terms. Argument reduction modulo the relevant period keeps every nonzero sine argument at distance at least $1/(2N)$ from an integer, so $O(b+d+\log N)$ working bits suffice including guard bits up to a constant factor. Sine and log at these precisions have polynomial bit cost. The bound applies even when the individual terms largely cancel.

For an oscillation of period $r$, a unit forward difference multiplies its first Fourier mode by $e^{2\pi i/r}-1$. The $d$th difference attenuates its magnitude by at least a factor $(r/(2\pi))^d$ for $r>2\pi$. This explains the precision tradeoff for reconstruction from these readings. The theorem bounds the truncation error for the stated increasing order and does not establish a lower bound for every fixed-order evaluator.

For a positive integer stride $h$, the same integral identity for $\Delta_h^d$ has a factor $h^d$ and the stencil has length $dh$. Checking a neighborhood of radius $4dh+1$ gives tail at most $2h(d-2)!(4d)^{1-d}$. Thus logarithmic strides still cost polynomial bit time (increasing $d$ by $O(\log(2h))$ absorbs the prefactor). On a period-$r$ mode the multiplier becomes $(e^{2\pi i h/r}-1)^d$. Using $h$ of order $r$ can avoid the small multiplier, but this direct evaluator then scans a number of indices of order at least $r$. A faster way to sum such widely separated differences would need a different argument.

## One fixed reading suffices

Evenness of $f_N$ gives $\Delta^2 f_N(-1/2)=f_N(3/2)-f_N(1/2)$. Denote this difference by $B_N$. The triple-angle identity and $|1-z^N|=2$ at both points give exactly
$$
 e^{B_N}=\frac{1+2\cos(\pi/N)}
 {(1+2\cos(\pi/p))(1+2\cos(\pi/q))}.
$$
The expression is positive even at the smallest permitted prime, three.

Let $s=p+q$. To test a candidate real sum $s\ge2\sqrt N$, let $P,Q$ be the two positive roots of $t^2-st+N$, and use that pair in the displayed formula for a predicted log reading $B(s)$. Restrict to $s\le N/3+3$, so $P,Q\ge3$. Put $x=P^{-2}$ and $y=Q^{-2}$, with $xy=N^{-2}$. The sine product gives the convergent expansion
$$
 g(x)=-\log\frac{1+2\cos(\pi\sqrt{x})}{3}
     =\sum_{m\ge1}\frac{\zeta(2m)(3^{2m}-1)}{m4^m}\,x^m .
$$
Indeed $1+2\cos u=\sin(3u/2)/\sin(u/2)$. Every coefficient is positive and the first is $\pi^2/3$. Up to a known additive constant $B(s)=g(x)+g(y)$. At fixed product $xy$, each $x^m+y^m$ increases with $T=x+y$ on this domain, as seen by writing $x=N^{-1}e^v,y=N^{-1}e^{-v}$ for $v\ge0$. Therefore increasing $T$ by $\Delta T$ increases $B$ by at least $(\pi^2/3)\Delta T$. Since
$$
 T=(s^2-2N)/N^2 ,
$$
the predicted readings at consecutive integer sums differ by more than $4\pi^2/(3N^{3/2})$. An absolute input error $N^{-3/2}$ leaves ample room for the calculation and rounding.

Binary-search the integer range $[\lceil2\sqrt N\rceil,\lfloor N/3+3\rfloor]$ on this increasing function and test the neighboring candidate sums. Evaluating the comparison values to error below $N^{-3/2}$ is sufficient. Comparisons outside the two neighboring sums have a fixed sign with this tolerance. Check $s^2-4N$ for a perfect square and verify the resulting factor by division. Computing the larger root first and the smaller as $N/Q$ avoids subtracting nearly equal quantities. All operands and the required real precision have $O(\log N)$ bits, and there are $O(\log N)$ comparisons.

## Connection with the arithmetic at the missing Euler factors

For bounded $q/p$ the expansion above gives
$$
 B_N=\log\frac{1+2\cos(\pi/N)}{9}
       +\frac{\pi^2}{3}(p^{-2}+q^{-2})+O(N^{-2}).
$$
The leading unknown at this resolution already occurs in a principal Dirichlet $L$-value. In fact there is an exact identity at every factor ratio,
$$
 L(2,\chi_{0,N})/\zeta(2)=(1-p^{-2})(1-q^{-2})
   =\frac{(N+1)^2-(p+q)^2}{N^2}.
$$
Thus the values on consecutive integer sums are separated by at least $4/N^{3/2}$ in this normalization. This is also the elementary Jordan totient identity $J_2(N)=(N+1)^2-(p+q)^2$. The branch already used the Jordan totient for collision counts. Here its second-order information reappears in an adjacent complex-magnitude ratio. Johansson's high-precision complexity theorem fixes the Dirichlet character. Its primitive-character reduction for an imprimitive input leaves precisely the local Euler factors displayed here. A zero-location theorem alone supplies neither of these two local correction terms. [Johansson, §1 and Theorem 1](https://arxiv.org/pdf/2110.10583#page=2) · [Earlier collision-count use of the Jordan totient](quartic-collision-mean.md) · [Comparison of the RH proof with the factoring goal](rh-multiplicity-transfer.md)

For comparison, reciprocity already gives the exact identity $2\Phi_N'(1)=\varphi(N)$ by logarithmic differentiation, since $\Phi_N(1)=1$. The present test uses only magnitudes of two nearby samples and compares them with quantities that can be evaluated from the index. Bzdęga, Herrera-Poyatos and Moree study cyclotomic values and logarithmic derivatives at roots of unity. Herrera-Poyatos and Moree express higher derivatives at special points using Jordan totients and other arithmetic functions. Brent's Gauss and Aurifeuillian identities compute factors of special polynomial values. These results supply analytic and algebraic precedents. The input needed here is the particular magnitude ratio at orders dividing $2N$, to a precision uniform in the unfactored index. The screen found no such evaluator. [Values at roots of unity](https://arxiv.org/abs/1611.06783) · [Higher derivatives](https://arxiv.org/abs/1805.05207) · [Brent](https://arxiv.org/abs/1004.5466)

## Checks

The growing-order evaluator passed 92 comparisons at 8, 24, 48 and 96 bits against the factor-supplied formula. It returned the public baseline 51 times and found a proper gcd 41 times on stencils around the small test factors. That split rate is specific to these fixtures. Three additional growing-order checks on a 511-bit product exercised two public baselines and one scan deliberately placed by a factor. A separate test supplied the fixed log reading with both signs of the maximum allowed error on eight inputs up to 648 bits, including the close 511-bit pair. Bisection returned a verified divisor in all 16 cases. Three small readings were also checked directly by summing logs over the primitive roots. [Reproducible checker using mpmath](check_cyclotomic_local_log.py) · [Related energy concentration result](cyclotomic-energy-sampling.md)
