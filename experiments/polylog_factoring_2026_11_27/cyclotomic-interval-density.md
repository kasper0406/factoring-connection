# Factoring from the frequency of odd intervals in a binary cyclotomic polynomial

Let $N=pq$ for distinct odd primes $p<q$. Write the coefficients of the ordinary polynomial $\Phi_N$ in positions $0,\ldots,N-1$, padding with zeros. Given $0\le k<N$, choose a start $x$ uniformly from $0,\ldots,N-k-1$. Let $P_N(k)$ be the probability that positions $x+1,\ldots,x+k$ contain an odd number of nonzero coefficients. The empty interval has probability zero.

**Theorem.** Splitting $N$ and evaluating $P_N(k)$ to additive error $0.001$ for prescribed $0\le k\le\lfloor N/4096\rfloor$ reduce to one another in deterministic polynomial bit time. Factoring takes $O(\log N)$ aggregate readings and $O(1)$ final gcd candidates. Each error may be adversarial within the tolerance. The evaluator receives only $N,k$. Given the factors, the exact numerator can also be computed in polynomial bit time for every $0\le k<N$.

The open step is computing the readings from the unfactored input. The theorem covers distinct odd semiprimes and uses no hypothesis on prime distribution. The branch's two-period formula led first to a modulated correlation with only two surviving Fourier terms. Ordinary, unweighted intervals suffice here. [Two-period formula](padded-quarter-factor-periods.md) · [Modulated calculation](cyclic-parity-moment.md) · [Checker](check_cyclotomic_interval_density.py)

The Fourier-energy follow-up locates where direct quadrature would have to sample. A separate calculation evaluates high-order log differences on the unfactored input and gives a precision target for one fixed difference. [Concentration theorem](cyclotomic-energy-sampling.md) · [Local logarithmic readings](cyclotomic-local-log.md)

## The short-interval signal

Let $H(x)$ indicate membership in $S=\langle p,q\rangle$, with $H(x)=0$ for negative $x$. The identity $\Phi_N(X)/(1-X)=\sum_{x\in S}X^x$ gives the coefficient $a_j=H(j)-H(j-1)$. Thus the event in $P_N(k)$ is exactly $H(x+k)\ne H(x)$. [Moree, Theorem 1](https://arxiv.org/abs/1308.3972)

Write $[x]_m$ for the least nonnegative residue and put $e=p[p^{-1}]_q$. For $0\le x<N$, define
$$
 A_x=[p^{-1}x]_q/q,\qquad B_x=[q^{-1}x]_p/p .
$$
The smallest nonnegative candidate coefficients of a representation give $N(A_x+B_x)\in\{x,x+N\}$. The smaller value occurs exactly for $x\in S$. Therefore $H(x)=1+x/N-A_x-B_x$. This is the two-coin formula. [Popoviciu](https://ictp.acad.ro/ro/asupra-unei-probleme-de-partitie-a-numerelor/)

For uniform $x\bmod N$, the variables $A_x,B_x$ are independent uniform grids by CRT. Set $s=k/N,\ a=A_k=[ek]_N/N,\ b=B_k$, and $l=\lfloor a+b\rfloor$, so $a+b=s+l$. On adding $k$, let $U,V$ be the carries from $A_x+a,B_x+b$ and let $W$ be the wrap of $x+k$ past $N-1$. Then $U,V$ are independent Bernoulli variables with means $a,b$, and $\mathbb E W=s$. The cyclic membership difference is $U+V-l-W$. Removing $W$ changes its mean absolute value by at most $s$.

If $l=0$, then $\mathbb E|U+V|=s$ and $0\le a\le s$, so its distance to $2a(1-a)$ is at most $s$. If $l=1$, independence gives $\mathbb E|U+V-1|=1-a-b+2ab=2a(1-a)+s(2a-1)$. Conditioning the cyclic disagreement bit on the absence of a wrap changes its mean by at most $s$. Thus for every $0\le k<N$,
$$
 \boxed{|P_N(k)-2a(1-a)|\le 3k/N,\qquad a=[ek]_N/N.}
$$
In particular, the factors give a deterministic $0.001$-accurate evaluator throughout the promised range since $3/4096<0.001$.

A signed sum of the coefficients also has an efficient approximation. Its mean over the same intervals is the difference between the sums of $H$ over the last and first $k$ positions, divided by $N-k$, by telescoping. Returning zero estimates this signed quantity to within $1/4095$ on all promised widths. The factor signal comes from taking absolute value for each interval **before** averaging.

## Deterministic decoding and bit cost

A reading clipped to $[0,1/2]$ differs from $d=2a(1-a)$ by at most $0.001+3/4096$. On that interval $g(d)=-\cos(\pi\sqrt{1-2d})$ equals $\cos(2\pi a)$ at this $d$ and has Lipschitz constant $\pi^2$, by $|\sin t|\le |t|$. Hence the resulting cosine error is less than $0.018$. Allow $0.02$ after numerical rounding.

Trial division through $65536$ handles inputs with a small prime factor. Otherwise set $K=\lfloor N/4096\rfloor$ and let $H_*=2^J$ be the largest power of two at most $K/2$. Search the powers of two for a reference $r\le H_*$ with measured cosine of magnitude at most $0.74$. Write $\|t\|$ for distance to the nearest integer. A distance in $[1/8,3/8]$ qualifies since $1/\sqrt2+0.02<0.74$. If $\|e/N\|>3/8$, doubling once puts the distance in $(0,1/4)$. While the distance is below $1/8$, doubling doubles it exactly. Both $\|e/N\|$ and $\|2e/N\|$ are at least $p/N$, since their nonzero distances times $N$ are multiples of $p$. The first tested power reaching the target interval is at most $\max(2,N/p)< H_*$ after trial division.

Choose the sign $v=\pm e$ making $\sin(2\pi vr/N)>0$. For cosine readings $c_t$, approximate the sine at $h$ by
$$
 (c_{|h-r|}-c_{h+r})/(2\sqrt{1-c_r^2}).
$$
All widths are at most $K$. The reference cosine has true magnitude at most $0.76$. Its sine estimate changes by less than $1.18(0.02)$, using the derivative of $\sqrt{1-t^2}$, and the estimated reference sine is at least $\sqrt{1-0.74^2}$. The sine error at $h$ is therefore below $0.066$. The estimated complex vector is within $0.07$ of the true unit vector. Its phase from atan2, even after rounding to $1/1024$ turn, is within $1/16$ turn.

At $h=2^j$ let $y_j$ be the observed phase modulo one. Set $z_0=y_0$ and $z_j=y_j+\operatorname{round}(2z_{j-1}-y_j)$. Inductively this selects a consistent lift since twice the old error plus the new error is at most $3/16<1/2$. For a fixed integer $m$, $Nz_J/H_*$ is within $N/(16H_*)$ of $v+mN$. Test all integers in that interval with a unit of slack and return a verified proper gcd with $N$. The true candidate has gcd $p$. Since $H_*>K/4$, the number of candidates is bounded by an absolute constant for all factor ratios.

There are $O(\log N)$ distinct requested widths. Fixed-precision rational approximations of the transcendental functions suffice with the indicated slack. The unwrapped ticks and gcd operands have $O(\log N)$ bits. Thus the operations outside the readings have polynomial bit complexity. A bounded-error randomized evaluator with independent calls can be amplified to failure probability at most $1/(10Q)$ per reading for a deterministic upper bound $Q=O(\log N)$ on their number. A union bound then applies and each proposed split is checked by division.

## How short can all the requested intervals be?

**Corollary.** For any fixed nonnegative integer $C$, it suffices to supply the same $0.001$-accurate readings for widths at most $K=\lfloor\sqrt N/\lceil\log_2 N\rceil^C\rfloor$. The number of oracle calls is still $O(\log N)$. The extra work is deterministic polynomial in the bit length for every fixed $C$.

Assume $K\ge4$ and $K\le N/4096$. For fixed $C$ the finite initial range can be handled by trial division. Use the same search with the largest power $H_*\le K/2$. If a reference exists, unwrapping locates one sign of $e$ modulo $N$ to within $N/(16H_*)$. A missing reference also localizes the frequency. At every tested power the true distance from an integer must lie outside $[1/8,3/8]$. After the first doubling it is below $1/8$, since doubling either outer interval puts the result at distance at most $1/4$. Each subsequent doubling then doubles its distance and leaves it below $1/8$. Consequently $\|2e/N\|<1/(4H_*)$. In this case $e$ modulo $N$ lies within $N/(8H_*)$ of either zero or $N/2$ on the circle.

In both cases there are at most two public centers and radius $O(N/K)$. Cover each neighborhood by $O(1+\sqrt N/K)$ intervals of radius at most $\lfloor\sqrt N\rfloor$, allowing integer rounding at the centers. For each integer center $b$, apply Coppersmith's univariate small-root theorem to the two monic quadratics
$$
 (b+X)(b+X-1),\qquad (b+X)(b+X+1)\pmod N .
$$
One contains the desired integer offset since $e(e-1)=0\bmod N$ and $(-e)(-e+1)=0\bmod N$. The fixed-degree theorem lists all integer roots with $|X|\le\sqrt N$ in polynomial bit time. Testing the gcd of $b+X$ with $N$ finds a proper divisor. The interval count is polynomial in $\log N$ for the stated $K$. This invokes Coppersmith's proven exponent for univariate modular roots. The interval-density estimator is the missing premise. [Coppersmith, Theorem 1 and Corollary 1, p. 243](https://nymity.ch/anomalous-tor-keys/bibliography/pdf/Coppersmith1997a.pdf#page=11)

## Exact reference computation with the generators supplied

Set $M(t)=\#\{x\in S:0\le x<t\}$, with zero for $t\le0$. For $0<t\le N$ every representation counted is unique. Write $I,r=\operatorname{divmod}(t-1,p)$. Summing the lattice points in $pi+qj<t$ by columns yields
$$
 M(t)=I+1+\sum_{i=0}^I\lfloor(pi+r)/q\rfloor .
$$
The Euclidean floor-sum algorithm strips integer parts and transposes the remaining lattice-point count, exchanging slope and denominator as in the Euclidean algorithm. This takes $O(\log N)$ arithmetic steps on $O(\log N)$-bit integers.

Let $\mathrm{Ap}(S,k)=\{y\in S:y-k\notin S\}$. Write $k=mp+vq$ with $0\le m<q$. The canonical form of an element of $S$ is $ip+jq$ with $0\le i<q,\ j\ge0$. In columns $i\ge m$, subtracting $k$ leaves level $j-v$. In columns $i<m$, the reduced level is $j-v-p$. Hence
$$
 |\mathrm{Ap}(S,k)|=(q-m)\max(0,v)+m\max(0,v+p).
$$
These sets for arbitrary integer shifts already appear in the Feng–Rao literature, which uses the two generators in its coordinate description. [Delgado, Farrán, García-Sánchez and Llena, §§2–3](https://arxiv.org/abs/1306.2862)

Over the integer line the number of changes from $H(x)=0$ to $H(x+k)=1$ is $|\mathrm{Ap}(S,k)|$. The difference of the two directional counts is $k$ by telescoping from the constant zero tail to the constant one tail. Removing negative starts subtracts $M(k)$ disagreements. Removing starts $x\ge N-k$ subtracts the number of gaps in the final $k$ positions. The symmetry $H(F-x)=1-H(x)$, with $F=N-p-q$, reflects these gaps to $M(k-p-q+1)$. Indeed $F-(ip+jq)=(q-1-i)p+(-1-j)q$ in canonical coordinates for all integer levels. Consequently
$$
 (N-k)P_N(k)=2|\mathrm{Ap}(S,k)|-k-M(k)-M(k-p-q+1).
$$
This computes exact large-input reference readings and identifies where the hidden generators enter.

## Why sampling ordinary root-of-unity values misses the binary weight

Try forming the word of interval parities over $\mathbb F_2$ by sweeping the start once around the full circle. At most $k$ of its $N$ entries are wrapping windows. Its polynomial is $\Phi_N(X)(1+X+\cdots+X^{k-1})$ modulo $X^N-1$, up to a cyclic shift, since each interval sums the support modulo two. For $k=0$ the word is zero. In characteristic two $X^N-1$ is separable and $\Phi_N$ vanishes at every primitive $N$th root. At roots of order $p$ or $q$ it is nonzero. The geometric factor vanishes there exactly when the order divides $k$. At one, the value is $k\bmod2$. Consequently the linear complexity of the cyclic parity word is exactly
$$
 (p-1)\mathbf1_{p\nmid k}+(q-1)\mathbf1_{q\nmid k}+(k\bmod2).
$$
Indeed the minimal recurrence of a squarefree-period word has one root per surviving Fourier index, by the finite-field spectrum criterion. For a unit width this rules out a polynomial-length binary shift register on balanced inputs. Also, every nonconstant Fourier reading at a supplied index coprime to $N$ is zero. Any other nonzero index already gives a factor by gcd. This calculation concerns pointwise evaluations at $N$th roots and dense recurrence length. It leaves open implicit operations that estimate the real fraction of ones. [Massey and Serconek](https://www.isiweb.ee.ethz.ch/papers/arch/mass-inspec-1996-2.pdf) · [Earlier branch calculation for a different binary word](quarter-binary-spectrum.md)

## Literature screen and checks

The branch already studied a centered partial coefficient sum, a scaled quarter-bit oracle with a 1982 precedent, and an autocorrelation of Salié sums. Moree supplies the membership word. The Feng–Rao paper supplies the geometry of translated semigroups. Cafure and Cesaratto give a word algorithm with the prime generators supplied and complexity linear in the output size. Shparlinski and Wijaya estimate how often a modulus has a specified *total* number of nonzero coefficients. The present guarantee concerns the interval density at a requested width on one supplied modulus. The screen found no unfactored evaluator for it. [Earlier partial coefficient sum](padded-quarter-odd-multiples.md) · [Branch literature audit](literature-novelty-audit.md) · [Cafure and Cesaratto](https://arxiv.org/abs/2109.07544) · [Nonzero coefficient statistics](https://arxiv.org/abs/2307.07229)

Direct enumeration checked the numerator, the $3k/N$ bound and the binary recurrence length for all 10,805 widths across 45 semiprimes. On inputs of 36, 92, 188 and 648 bits, the exact factor-assisted count supplied each reading with a perturbation of magnitude $0.001$. The decoder returned verified divisors using 66, 233, 521 and 1,902 distinct widths. It received only $N$ and the perturbed readings. The default checker uses the Python standard library. The optional PARI/GP check uses actual univariate lattice root finding. It recovered factors at 36 and 92 bits using a cutoff of $8\lceil\sqrt N\rceil$, and on $1{,}000{,}037\cdot1{,}000{,}039$ using a cutoff of 25,000. On that last input all 14 cosine readings failed the reference test and the two-center fallback found a divisor. Run the checker with the optional argument `--gp gp` to exercise these three cases. [Reproduce the checks](check_cyclotomic_interval_density.py)
