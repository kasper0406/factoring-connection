# Two prime periods in the padded quarter bit

Let $N=pq$ for distinct odd primes. The even quarter-parity event is a two-coin representation bit. Subtracting its public forecast and extending the result by odd symmetry gives the sum of one sawtooth of period $p$ and another of period $q$. On the actual padding primes, any predictor with accuracy $3/4+\gamma$ yields a randomized split in polynomial time in $\log N$ and $1/\gamma$ for inverse-polynomial $\gamma$. The decoder takes a gcd of each recovered frequency with $N$ directly. The result allows any ratio $q/p$. [Prime-padding oracle](fixed-quarter-prime-padding.md) · [Odd-multiple criterion](padded-quarter-odd-multiples.md) · [Checks](check_padded_quarter_factor_periods.py)

## Orient the odd-multiple event

For the least residue $0\le D<N$, define $E(D)=1$ if $2D=ap+bq$ with positive odd $a,b$, and zero otherwise. Write $\langle x\rangle_m$ for the unique representative in $[-(m-1)/2,(m-1)/2]$ and $s_m(x)=\langle x\rangle_m/m$. Then

$$
R(D):=E(D)-D/N=-s_q(p^{-1}D)-s_p(q^{-1}D),
$$

with each inverse taken in the subscript modulus. To verify this, choose $a=q+2\langle p^{-1}D\rangle_q$ and $b=p+2\langle q^{-1}D\rangle_p$. These are the unique positive odd candidates below $2q,2p$, respectively. The sum $ap+bq$ is positive and less than $4N$, and equals $2D\bmod 2N$. It therefore equals $2D+2N(1-E(D))$. Dividing by $2N$ proves the identity, including $D=0$. This is the shifted two-denomination formula of Popoviciu. Oddness of the sawtooths gives $E(N-D)=1-E(D)$ for $0<D<N$. [Popoviciu, *Asupra unei probleme de partiție a numerelor*](https://ictp.acad.ro/ro/asupra-unei-probleme-de-partitie-a-numerelor/) · [Beck and Robins, Theorem 1.5](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/beckrobins2.pdf#page=27)

For a requested $D$, set $k=4^{-1}D\bmod N$. The gate $A(D)=1$ if $k$ is a unit and $\ell=N+[k^{-1}]_N$ is prime. Otherwise return zero. At an eligible input put $d=\min(D,N-D)$. The [odd-multiple criterion](padded-quarter-odd-multiples.md) says that a correct raw parity bit $b$, counting $1<x\le N\ell/4$ with $x^2\equiv1\pmod{N\ell}$, has $E(d)=1-b$. Thus complement $b$ in the lower half and retain it in the upper half to obtain $E(D)$. The same transformation of a reported bit gives $Y(D)$ with exactly the same errors. The prime-sampling measure is uniform in the eligible $D$, one per $\ell\in(N,2N)$.

## The decoder

Use normalized Fourier coefficients with exponent $-2\pi i hD/N$. A local sawtooth has mean zero. For $0<|j|\le (m-1)/2$,

$$
|\widehat{s_m}(j)|=\frac{1}{2m|\sin(\pi j/m)|}\le\frac{1}{4|j|}.
$$

Indeed its first difference is $1/m-\mathbf1_{x=-(m-1)/2}$. The $q$-periodic term of $R$ has exactly the nonzero frequencies divisible by $p$, and the $p$-periodic term has exactly the nonzero multiples of $q$. At $p\mid h$, $N\nmid h$, the local index is $h\bmod q$: in a sum over $D\bmod q$, changing variables to $p^{-1}D$ changes index $h/p$ to $h$. The magnitude is therefore $1/(2q|\sin(\pi h/q)|)$, with the other case obtained by interchanging $p,q$. In particular every individual coefficient can already be evaluated from $N,h$: a unit index or zero has coefficient zero, and the gcd in the other cases supplies a factor. All nonconstant frequencies below $\min(p,q)$ vanish.

Let $F(D)=A(D)(2Y(D)-1)$, using the conditional expected sign for a randomized predictor. Only the **target residual** $R$ has the support just described. The prime gate and prediction errors can put frequencies anywhere in $F$. If $\rho$ is a positive lower bound for $\langle F,R\rangle$, retain local indices $0<|j|\le K=\lceil\rho^{-2}\rceil$. The two tails have disjoint support and combined squared norm at most $1/(4K)$. For $K\ge(m-1)/2$ the corresponding local tail is empty. The retained coefficients have total absolute weight at most $1+\log K$. Since $\|F\|_2\le1$, some retained frequency $h$ has

$$
|\widehat F(h)|\ \ge\ \frac{\rho}{2(1+\log K)},\qquad 1<\gcd(h,N)<N.
$$

The truncation is used only in the proof. The sampled Fourier algorithm takes chosen evaluations of $F$, lists all frequencies above this threshold and tests their gcds. It needs no component sizes or trial-division cutoff. Independent predictions at repeated queries suffice for randomized reports. [Query-access decoder and precision](quarter-fourier.md) · [Akavia, Goldwasser and Safra, Theorem 6](https://people.csail.mit.edu/akavia/2003-focsAGS.pdf)

For an exact oracle, put $\mu=(\pi(2N)-\pi(N))/N$. On a correct query $(2E(D)-1)R(D)\ge w(D)=\min(D/N,1-D/N)$. At most $\mu N/2+2$ grid points have $w<\mu/4$, so $\rho\ge(\mu/4)(\mu/2-2/N)$. Prime abundance alone gives an inverse-polynomial bound for large $N$.

More generally, pointwise
$$
(2Y(D)-1)R(D)\ \ge\ w(D)-\mathbf1_{Y(D)\ne E(D)}.
$$
The average of $w$ over eligible $D$ is $1/4+O_\varepsilon(N^{-1/16+\varepsilon})$, uniformly in $p,q$. To see this, its circle Fourier coefficients are $O((1+|h|)^{-2})$. Truncate at $N^{1/16}$. Each nonzero retained harmonic sums $e_N(4h\bar\ell)$ over the primes. Its reduced modulus $Q=N/\gcd(h,N)$ lies in $[N^{15/16},N]$, so the large-denominator bound of Fouvry and Shparlinski gives $O_\varepsilon(N^{15/16+\varepsilon})$ for the prime sum by subtracting two prefixes. Divide by the number of primes and absorb the logarithm into $\varepsilon$. Thus accuracy $3/4+\gamma$ gives $\rho\ge\mu(\gamma-O_\varepsilon(N^{-1/16+\varepsilon}))$. A smaller explicit bound such as $\mu\gamma/2$ works when the displayed error is at most $\gamma/2$. For the remaining range, $N$ is polynomial in $1/\gamma$ and trial division suffices. [Fouvry and Shparlinski, Theorem 3.1](https://www.impan.pl/shop/publication/transaction/download/product/82801#page=13) · [Prime-sum normalization](padded-quarter-prime-calibration.md)

## A public score can supply the signal

Let $Y_{\rm even}=1-b=E(d)$ be the indicator of even raw parity. Suppose a public, efficiently evaluable real score $|g(N,\ell)|\le1$ satisfies

$$
\left|\mathbb E_{\ell\ {\rm prime}\in(N,2N)}
       g(N,\ell)(Y_{\rm even}-d/N)\right|\ge\delta .
$$

This condition suffices for a split in randomized time polynomial in $\log N$, $1/\delta$ and the cost of evaluating $g$. Only the experiment measuring this expectation needs parity labels. The decoder queries the score alone. A rule that applies on a subset of primes can assign zero elsewhere. Its overall score is then its conditional score times the probability of that subset.

Set $\sigma(D)=+1$ for $2D<N$ and $-1$ otherwise. At eligible $D$ evaluate $G(D)=\sigma(D)g(N,\ell)$, and set $G(D)=0$ elsewhere. The complement identity gives $R(D)=\sigma(D)(Y_{\rm even}-d/N)$ there. Each eligible prime occurs once, so

$$
\langle G,R\rangle=\mu\,\mathbb E_\ell g(N,\ell)(Y_{\rm even}-d/N),
\qquad \|G\|_2\le\sqrt\mu .
$$

With $K=\lceil1/(\mu\delta^2)\rceil$, the discarded local harmonics contribute at most $\sqrt{\mu}/(2\sqrt K)\le\mu\delta/2$. Taking absolute values in the retained expansion therefore gives a proper-divisor frequency of $G$ of magnitude at least $\mu\delta/[2(1+\log K)]$, for either sign of the measured correlation. A public lower bound of order $1/\log N$ for $\mu$ suffices to choose the decoder parameters. This condition applies separately at each $N$ to the mean over its own padding primes.

## Binary recurrence and finite checks

The periodic word $E(D)\mathbin{\mathrm{xor}}(D\bmod2)$ is the XOR of the parities of the two signed representatives in the identity for $NR(D)$, since $N,p,q$ are odd. On an odd $m$-grid the parity of the centered representative changes at every step except the wrap, and its mean in characteristic two is zero by pairing opposite residues. Thus all nonconstant local frequencies survive. The minimal binary recurrence polynomial for this full word is $\Phi_p\Phi_q\bmod2$, of degree $p+q-2$. This statement concerns the full extension across all $D$, before gating or inserting predicted bits. [Finite-field Fourier criterion and the earlier scaled word](quarter-binary-spectrum.md)

The checker enumerated the odd representations and checked both period formulas and the Fourier magnitudes at 34,794 indices across 78 semiprimes. At $N=101\cdot109$, after flipping the 226 most damaging of 1,130 prime answers, the residual correlation was $0.00606$. A dense Fourier transform found frequency 6,868 above the certified threshold $0.000270$, and its gcd with $N$ was 101. The dense transform is a finite check. The polynomial-time theorem uses the sampled decoder and assumes an eligible-query predictor with the stated accuracy.
