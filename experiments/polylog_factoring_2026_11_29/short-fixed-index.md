# Deterministic semiprime splitting from short readings of one fixed function

Let $F(M)=\sum_{h^2=1\bmod M}\sec^2(\pi h/M)$ and $J(M)=1/F(M)$. Suppose $n$ is a product of two distinct odd prime powers, with $b=\operatorname{bitlength}(n)$. A deterministic polynomial-bit algorithm splits $n$ using only the values $J(n\ell)$ for odd primes $\ell=O(b)$. It suffices to read each value to absolute error $2^{-30}\ell^{-8}$, using $O(\log b)$ **total output bits** with a fixed-point representation. A quarter of the logarithmic weight of the padding primes may be arbitrarily corrupted. All queried integers have at most $b+O(\log b)$ bits. This is a reduction to one bounded function with no free frequency or witness parameter. The open step is to produce these readings from the unfactored integer. [Implementation](short_fixed_index.py) · [Earlier high-moment decoder](positive-theta-factoring.md)

## One measurement gives at most four possibilities modulo a small prime

Choose the unique mixed root $s$ with $0<s<n/2$, and put $t=s/n$. For an odd prime $\ell\nmid n$ let $v=n^{-1}\bmod\ell$ and $r=-sv\bmod\ell$, represented in $[0,\ell)$. The two lifts of $s$ to roots of unity modulo $n\ell$ are $s+n(r\pm v)\bmod n\ell$. Together with the negative lifts and the four lifts of the two public roots, this gives
\[
 F(n\ell)=P+2H,\qquad H=B(x+c)+B(x-c),\qquad
 B(z)=\sec^2(\pi z),\quad x=(r+t)/\ell,\quad c=v/\ell .
\]
Here $P=2[B(1/(n\ell))+B((1/n-2v)/\ell)]$ is public. In both summands the normalized distance to a half-integer is at least $(1/2-1/n)/\ell$, since $\ell$ is odd. Hence $P\le12\ell^2$ for $n\ge15$, and $H\ge2$. No approximation to $s/n$ is required in advance.

With $C=\cos(2\pi c)$ and $y=\cos(2\pi x)$, the two hidden terms have the exact expression
\[
 H=4(1+Cy)/(y+C)^2 .
\]
Indeed, substituting $B(z)=2/(1+\cos(2\pi z))$ and multiplying denominators gives $(1+Cy)^2-(1-y^2)(1-C^2)=(y+C)^2$. The CRT phases are finite. Inverting the quantity removes the possible pole from the ensuing polynomial equation.

Write $z=J(n\ell)$, $|Y-z|\le e_\ell=2^{-30}\ell^{-8}$, and set $g=8Y/(1-PY)$. At $Y=z$ this quotient equals $4/H$. We have $1-Pz=2H/(P+2H)\ge1/(4\ell^2)$ and $1-PY\ge1/(8\ell^2)$. Thus $|g-4/H|\le256\ell^4 e_\ell$. Define the monic quadratic
\[
 p(y)=(y+C)^2-g(1+Cy).
\]
For the true $y$, $|p(y)|\le512\ell^4e_\ell<\tau/8$ for $\tau=2^{-16}\ell^{-4}$. For any real monic quadratic, $|p(y)|\le\tau$ lies in at most two intervals of width at most $2\sqrt{2\tau}$ each: complete the square, and use $\sqrt{u+w}-\sqrt{u}\le\sqrt w$. Within either monotone half-period of cosine, values $\cos2\pi a,\cos2\pi a'$ differ by at least $8|a-a'|^2$, by the sine product formula. The preimage on the unit circle is therefore contained in at most four arcs, each shorter than $1/(4\ell)$.

For each $r'=0,\ldots,\ell-1$, the possible $x=(r'+t)/\ell$ occupy the half-cell $[r'/\ell,(r'+1/2)/\ell]$. Successive half-cells leave gaps of $1/(2\ell)$, so each arc meets at most one. Return the at most four residues $-r'n\bmod\ell$ of the surviving half-cells. The true $s\bmod\ell$ is among them. This is a use of the actual range $0<t<1/2$ and the algebraic degree of the paired trigonometric response. The four-root bound counts all ambiguous inverses.

Only polynomial-precision arithmetic is required. Each cell is on a monotone cosine arc, so its image endpoints suffice. The implementation uses outward-rounded balls at those endpoints and the endpoints obtained by completing the square. For an explicit slack argument, arithmetic errors of $o(\ell^{-8})$ in the bounded quadratic coefficients and cosines yield $o(\ell^{-4})$ endpoint error even after a square root at zero. Using slightly enlarged intervals still gives length less than $1/(4\ell)$ in phase and includes the true point by the strict tolerance margin. The lower bound on $1-PY$, the public pole distances above, and rational trigonometric arguments permit this precision with $O(b+\log\ell)$ working bits for the promised fixed-point input. Zero is an admissible reading when the mass is sufficiently large. Ill-conditioned or oversized lists from corrupted measurements can be discarded.

## Combining the residue lists

Use successive odd primes until their product $V$ exceeds $2^{32(b+1)}$, returning any prime divisor of $n$ encountered. By the prime number theorem the largest queried prime is $O(b)$ and there are $O(b/\log(b+1))$ queries asymptotically. Precision for the rational returned value can be fixed to a dyadic mesh of spacing at most $e_\ell$. Because $0<J(M)\le1$, this takes at most $32+8\lceil\log_2\ell\rceil$ bits including endpoints.

Here is a constant-dimensional version of the archive's Chinese remainder list recovery. Let $k_\ell\le4$ be each list size. Lift the entries in each of four positions across the primes by CRT to integers $u_i\bmod V$, filling unused positions with zero. For $j=0,\dots,8$ form
\[
 L_j(X)=\left(\prod_{\ell:k_\ell>j}\ell\right)\prod_{i=1}^j (X-u_i).
\]
For every good prime all nine polynomials vanish modulo that prime at $s$. Centering the lower coefficients modulo $V$ preserves these congruences. In the coefficient lattice of $L_j(nX)$ the triangular determinant is $n^{36}\prod_\ell\ell^{k_\ell}\le n^{36}V^4$. LLL yields a nonzero vector of Euclidean length at most $4n^4V^{4/9}$. The corresponding integer polynomial has absolute value at $s$ at most three times that bound by Cauchy–Schwarz, as $|s/n|<1$. This is less than $V^{3/4}$ since $V>2^{32(b+1)}$. If the corrupted primes have product at most $V^{1/4}$, the good product is at least $V^{3/4}$ and divides the value. It must vanish over the integers. List the integer roots of the resulting polynomial, of degree at most eight, and verify $s^2=1\bmod n$ and a proper $\gcd(s-1,n)$. All arithmetic operands, lattice entries, and polynomial coefficients have polynomial bit length. This gives deterministic polynomial bit complexity outside the readings. [Goldreich, Ron and Sudan, *Chinese Remaindering with Errors*](https://www.wisdom.weizmann.ac.il/~oded/PSX/crt.pdf) · [Cohn and Heninger, ideal forms of Coppersmith's theorem](https://arxiv.org/abs/1008.1284) · [Archive CRT list decoder](rational-square-buckets.md)

## A classical exponential sum with both parameters fixed

The same short-prime decoder works for an explicitly summable function of the modulus. Let $e_M(z)=\exp(2\pi iz/M)$, let $G_M$ be the ordinary quadratic Gauss sum, and write
\[
 D(M)=\frac{1}{G_M}\sum_{x\in(\mathbb Z/M)^\times}
        \left(\frac{x}{M}\right)e_M(x+x^{-1})
      =\sum_{h\in H_M} e_M(2h).
\]
The equality is the classical Salié transformation. The archive proves the version for all odd $M$ by one quadratic Gauss sum. Here both integer parameters in the original sum are precisely 1 at every query. The value is real and $|D(n\ell)|\le8$. [Archive identity and earlier varying-scale decoder](../polylog_factoring_2026_11_27/salie-quarter.md) · [Duke, Friedlander and Iwaniec, Kloosterman–Salié–Weyl transformations in §6](https://www.math.ucla.edu/~wdduke/preprints/weylsums.pdf)

For $r=[-2sv]_\ell$ and $r_0=[-2v]_\ell$, the cosine addition formula gives
\[
 D(n\ell)=4\cos(4\pi v/\ell)\left[
    \cos(2\pi(r_0+2/n)/\ell)+\cos(2\pi(r+2t)/\ell)\right].
\]
The prefactor has absolute value at least $4/\ell$, because $\ell$ is odd and $|\cos(4\pi v/\ell)|\ge\sin(\pi/(2\ell))$. Hence absolute error $1/(256\ell^3)$ leaves a cosine interval of width at most $1/(512\ell^2)$ after removing the public term. Its preimage has at most two monotone arcs of length less than $1/(4\ell)$. Here $0<2t<1$, so the possible phases occupy full cells $[r/\ell,(r+1)/\ell]$. Each arc meets at most two cells. The resulting list of $-nr/2\bmod\ell$ contains $s\bmod\ell$ and has size at most four. The same lattice and corruption theorem applies. This alternative uses about $3\log_2\ell+O(1)$ bits per reading. A sufficient averaged target is
\[
 \sum_\ell (\log\ell)\ell^6|\widehat D(n\ell)-D(n\ell)|^2
 \le \log V/(4\cdot256^2).
\]
Markov's inequality then gives the quarter-weight guarantee for each input $n$. Dartyge–Martin apply directly to the polynomial $(x-1)(x+1)$ and frequency 2. Their Theorem 1 estimates the cumulative sum over moduli through $X$ by a linear main term with error $O(X^{4/5+\varepsilon})$. Differencing at consecutive integers leaves an error of that order. Duke–Friedlander–Iwaniec treat weighted averages of quadratic Weyl sums over moduli. The bound needed here is a mean-square error for labeled estimates along the short multiples of each fixed input. [Dartyge and Martin, Theorem 1](https://arxiv.org/pdf/1802.09090#page=2) [Duke, Friedlander and Iwaniec, *Weyl sums for quadratic roots*](https://doi.org/10.1093/imrn/rnr112)

Every term on the left defining $D$ is computable without factors. Direct summation takes $O(M\operatorname{poly}(\log M))$ bit operations at the requested precision. Even the optimal unbiased independent one-term sampler for the **real** normalized sum has variance $\Omega(M)$ on each sufficiently large three-component modulus in this family. In fact its optimal second moment is $M^{-1}(\sum_{x\in U_M}|\cos\theta_x|)^2$ with $\theta_x=2\pi(x+x^{-1})/M-\arg G_M$. The absolute cosine sum is at least its squared-cosine sum, which is $\varphi(M)/2+O(\tau(M)\sqrt M)$ by the untwisted Kloosterman bound at $(2,2)$; this is $\Omega(M)$ since $M$ has at most three prime divisors. Subtracting $D(M)^2\le64$ gives the variance bound. Thus independent averaging for root-mean-square error $1/(256\ell^3)$ takes $\Omega(M\ell^6)$ draws. This argument concerns sampling individual terms. It leaves open evaluation that uses cancellation across terms. [Estermann, *On Kloosterman's sum*](https://www.cambridge.org/core/journals/mathematika/article/abs/on-kloostermans-sum/DED1120FD0994F590EA6E980D07D0F43)

A second checker performed 40 endpoint tests using direct interval-arithmetic sums from the **unfactored** smaller moduli and checked the local residue lists against independent CRT roots. For the 150-bit factor-assisted control it recovered the same divisor with the same 96 corrupted blocks, using only the normalized fixed-parameter Salié readings. [Reproduce the direct sums and the large control](check_short_salie.py)

## What the tests and the literature establish

On 324 local checks using floor- and ceiling-quantized readings, the true mixed root residue occurred every time. Of the lists, 166 had one entry and 158 had two. Full deterministic decoding recovered a divisor at 20, 40 and 150 bits. The 40-bit modulus included a repeated prime. For the 150-bit input the largest padding prime was 3,449 and replacing every fifth answer by 1 corrupted 96 of 481 blocks. The program verified the precise quarter-weight bound. All reference values came from CRT enumeration using known factors. The largest output budget at that input was 128 fixed-point bits under the simple bound above; the $O(\log b)$ precision claim is asymptotic. [Reproduce the local and end-to-end checks](check_short_fixed_index.py)

The closest archive construction already combines small auxiliary primes, short local lists and error-tolerant lattice recovery to reconstruct prime squares from modular-square parity. Here one bounded scalar on $n\ell$ directly restricts a single mixed root to four classes. Goldreich–Ron–Sudan and the subsequent lattice literature supply the decoding principle. The new step checked here is the well-conditioned inverse quadratic and the four half-cells. The large-prime reduction for the same coefficient tolerates polynomial multiplicative distortion and a growing number of prime factors. It also gives a native two-prime forecast with a proved error rate. A polynomial-time algorithm producing sufficiently accurate short-prime readings on three prime-power components remains open. [Large-prime reduction and native forecast](fixed-index-prime.md) · [Counting obstruction with a growing number of primes](prescribed-first-query.md)
