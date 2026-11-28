# A cyclic correlation that selects exactly two hidden frequencies

For $N=pq$ with distinct odd primes $p<q$, let $R(x)=E(x)-[x]_N/N$, where $E(x)$ indicates that $2[x]_N$ is a sum of a positive odd multiple of each of $p,q$. The branch wrote $R$ as two centered sawtooths, one per prime. A quadratic measurement keeps the interaction between the two periods, with constant amplitude for every factor ratio. This is a concrete analogue of the isolation step in the finite-field Fourier path. It is an unconditional finite calculation. [Two-period proof](padded-quarter-factor-periods.md) · [Comparison with Alpöge and Zhang](rh-multiplicity-transfer.md)

Put $e_N(t)=\exp(2\pi i t/N)$ and use the normalized Fourier transform with negative exponent. Define
$$
 C_f(h)=\mathbb E_x e_N(-x) f(x-h)f(x+h)
       =\sum_j\widehat f(j)\widehat f(1-j)e_N((2j-1)h).
$$
The second equality follows by Fourier inversion and relabeling the frequency of the $x+h$ copy as $j$. Frequency-shifted second moments are classical in signal processing. Here the shift one forces a single CRT pair. [Gardner, *The spectral correlation theory of cyclostationary time-series*](https://doi.org/10.1016/0165-1684(86)90092-7)

Set $e=p[p^{-1}]_q$ and $u=2e-1\bmod N$. Thus $e$ is $0\bmod p$ and $1\bmod q$, and $u$ is a mixed square root of one. Apart from zero, the support of $\widehat R$ is the union of the nonzero multiples of the two primes. For both $j$ and $1-j$ to occur they must be on different axes, leaving exactly $e$ and $1-e$. The coefficient at $e$ is $i/(2q\sin(\pi/q))$, and the coefficient at $1-e$ is $i/(2p\sin(\pi/p))$. Indeed the local sawtooth $\langle t\rangle_m/m$ uses the centered representative, has first difference $1/m-\mathbf1_{t=-(m-1)/2}$, and has first coefficient $-i/(2m\sin(\pi/m))$. Both local sawtooths in $R$ have a minus sign and local frequency one at the corresponding CRT idempotent. Therefore
$$
 C_R(h)=-\kappa_N\cos(2\pi uh/N),\qquad
 \kappa_N=\frac1{2N\sin(\pi/p)\sin(\pi/q)}\ge\frac1{2\pi^2}.
$$
The fixed lower bound matters because $C_R(h)$ is a normalized average of bounded quantities. Dividing by $C_R(0)$ recovers the cosine. Absolute reading errors at most $0.0002$ give cosine errors below $0.01$, even allowing error in the divisor.

## Ordinary coefficients and a public baseline

Put $H(x)=\mathbf1_{[x]_N\in\langle p,q\rangle}$ and $Z(x)=H(x)-[x]_N/N$. Using least residues in the two-coin formula gives $Z(x)=1-[p^{-1}x]_q/q-[q^{-1}x]_p/p$. Its constant coefficient is $m_0=(1/p+1/q)/2$. Its first local coefficients are $1/(m(1-e_m(-1)))$ by a geometric sum. The constant cannot pair with frequency one because $\widehat Z(1)=0$. The same two terms give
$$
 C_Z(h)=\lambda_N\cos(2\pi uh/N),\qquad
 \lambda_N=-e^{i\pi(1/p+1/q)}\kappa_N .
$$

For the pair sign $B=2H-1$ and the public ramp $b(x)=2[x]_N/N-1$, one has $B=b+2Z$. Uniformly in $h$,
$$
 |C_B(h)-C_b(h)-4C_Z(h)|\le 12/p .
$$
For each of the two cross terms before its factor of 2, the zero-frequency contribution from $Z$ is at most $1/p$. Elsewhere use $|\widehat b(t)|\le 1/(2|t|_N)$ for $t\not\equiv0$, where $|t|_N$ is circular distance to zero. On the progression $f=jp$ take $j$ centered and nonzero modulo $q$. Then $|1-f|_N\ge p|j|-1\ge2p|j|/3$. Summing squares of $3/(4p|j|)$ gives less than $2/p^2$ on this progression, and analogously less than $2/q^2$ on the other. By Cauchy–Schwarz and $\|\widehat Z\|_2=\|Z\|_2\le1$, the nonzero terms contribute at most $2/p$. Each cross term has size at most $3/p$, proving the bound.

The normalization $T(0)=C_B(0)-C_b(0)=-C_b(0)$ is public since $B^2=1$. After trial division through $65536$, $|T(0)|\ge 2/\pi^2-12/p>0.2$. Readings of $C_B(h)$ with absolute error at most $0.001$, with the baseline and normalization evaluated to error $10^{-5}$ each, give cosine error below $0.01$ by taking the real part of $(C_B(h)-C_b(h))/T(0)$. The difference between the true numerator and $T(0)\cos(2\pi uh/N)$ is at most $24/p$.

To compute the baseline, split $[0,N)$ at $h$ and $N-h$ for $h$ reduced modulo $N$. On each piece the public ramps have a quadratic product. Binary concatenation evaluates the three weighted geometric sums $\sum_{j<L}j^t e_N(-j)$, $0\le t\le2$, in $O(\log N)$ arithmetic operations. Polynomial bit precision suffices. For example, unfold the concatenations as additions of at most $N$ rounded powers with coefficients of size $O(N^2)$. A unit-root power built by repeated squaring has error $O(N\epsilon)$ for local absolute errors $\epsilon\ll1/N$. The translations multiply by at most $O(N^2)$ along the full binomial shift, so $O(\log N)$ guard bits suffice for constant final precision.

For $L=[x-h]_N$ and $U=[x+h]_N$, the pair product is $+1$ when the memberships agree and $-1$ when they differ. On the circular interval $(L,U]$ their XOR is the parity of the number of nonzero ordinary coefficients of $\Phi_N$ plus $\mathbf1_{U<L}$. This follows from $H(j)-H([j-1]_N)=a_j-\mathbf1_{j=0}$. Thus the pair correlation is the first harmonic of a single interval bit with a known wrap correction. A signed coefficient sum behaves differently. After the wrap correction the signed difference $H(x+h)-H(x-h)$ has first harmonic
$$
 (e_N(h)-e_N(-h))\widehat{[x]_N/N}(1)
 =-\frac{e_N(h)-e_N(-h)}{N(1-e_N(-1))},
$$
because $\widehat Z(1)=0$. This signed reading is entirely public.

The common-sign phase decoder in the companion note applies to the cosine of $uh$. With widths unrestricted, use powers through $2^{\lceil\log_2 N\rceil}$ and round the final frequency to the nearest integer. A unit frequency on this odd grid reaches the reference phase interval within that range by the same doubling argument. A gcd of the recovered frequency minus one with $N$ splits $N$ for either sign. The companion theorem goes further by removing both the Fourier weight and the need for a cyclic wrap. [Unweighted reduction and bit complexity](cyclotomic-interval-density.md)

## Prescribing a shift in the earlier prime-padding construction

For a unit $D$ choose a prime $\ell>4$ in the residue class $4D^{-1}\bmod N$. In the CRT argument for quarter roots, a lift with local residue $\delta=\pm1\bmod\ell$ has displacement $\delta/(N\ell)$ from a point of the $N$-grid. That grid has distance at least $1/(4N)$ from each quarter boundary. The sign calculation and the included public lifts therefore depend only on $\ell^{-1}\bmod N$ for all these primes. For public lifts whose grid point is zero, the two positions are $\pm1$ and the count explicitly omits 1. Consequently the raw even-parity bit returns $E(D)$ in the lower half and its complement in the upper half, as in the earlier proof. A nonzero nonunit $D$ already yields a divisor by gcd, and $E(0)=0$. [Original CRT argument](fixed-quarter-prime-padding.md) · [Parity orientation](padded-quarter-odd-multiples.md)

Using the Dirichlet-GRH prime-number estimate in arithmetic progressions, random candidates for $\ell$ in that class in $[N^3,2N^3]$ give a prime in $O(\log N)$ expected trials for sufficiently large $N$. Indeed the weighted prime count has main term $N^3/\varphi(N)$ and error $O(N^{3/2}\log^2 N)$. The progression contains $O(N^2)$ candidate integers, and a prime contributes $O(\log N)$ weight. Deterministic polynomial-bit primality testing completes the sampler. The finitely many smaller inputs can use trial division. This changes the padded-oracle promise to larger moduli, up to $2N^4$. The earlier error guarantee for primes in $(N,2N)$ alone does not give accuracy at chosen shifts. Neither interval-density theorem requires prime pads. [Lee on GRH prime counts](https://arxiv.org/abs/2301.13457) · [Agrawal–Kayal–Saxena](https://doi.org/10.4007/annals.2004.160.781)

## Checks

Direct Fourier transforms of independently enumerated membership words checked all 1,034,576 lags on eight semiprimes in both residual conventions. Literal cyclotomic polynomials supplied 79,021 small windows for separate checks of the pair and signed readings. One hundred chosen prime pads were compared with the quarter-root count. Two complete pair-moment tables, at 10,807 and 1,022,117, gave divisors 101 and 1,009 after perturbations of size $0.001$. Larger centered controls use a factor-supplied cosine formula. The unweighted companion checker instead uses exact large-input interval numerators. [Weighted checker, NumPy, SymPy and mpmath](check_cyclic_parity_moment.py) · [Unweighted checker](check_cyclotomic_interval_density.py)
