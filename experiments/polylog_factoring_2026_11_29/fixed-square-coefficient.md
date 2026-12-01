# Factoring information and counting hardness in one integer coefficient

Let $n>1$ be odd. For a positive odd unit $c$, take the integer polynomial of degree below $n$
\[
K_{n,c}(X)=\left(\frac{\sum_{x=1}^{n-1}X^{cx^2}}{1+X^n}\right)\bmod(1+X^n).
\]
The earlier reflection proof gives exact division and an explicit sum for each coefficient. Write $C=[X]K_{n,c}$. The coefficient of $X$ in the monic case gives a factor whenever $n$ has exactly two distinct prime divisors. On general odd moduli, approximating the scaled coefficient family to absolute error $cn$ is already #P-hard, even when the input includes the prime factorization and a square witness. The hardness construction needs a growing number of distinct primes. [Reflection and theta samples](winding-square-prefix.md) · [Code](fixed_square_coefficient.py) · [Checks](check_fixed_square_coefficient.py)

## The coefficient as an oriented sum of roots

Write $H_n=\{h\bmod n:h^2=1\}$ and $H=|H_n|=2^{\omega(n)}$. For a unit $a$ supplied by the caller, let $c$ be the unique positive odd integer below $2n$ congruent to $(2a)^{-2}\pmod n$. Put $f(u)=1-4\|u\|$, with distance to the nearest integer. Then
\[
F_n(a)=-\frac{C}{cn}=\frac12\sum_{h\in H_n} f(ah/n).
\]
Indeed, the positive half-inputs contributing to $C$ are representatives $x$ of the pairs $\{\pm2ah\}$. Their summands are $(-1)^{(cx^2-1)/n}c(n-2x)$. The exponent has parity $x-1$. If $y$ is the even residue in the same pair, the summand is $c(2y-n)$. With $v=n\|ah/n\|$ the even residue is $2v$, proving the formula.

For $n=P Q$ with $P,Q$ distinct odd prime powers of coprime bases, take $c=1$. The even representative of the trivial pair is $n-1$. If $y$ is the even representative of the mixed pair, adding the two contributions gives
\[
C=2(y-1),\qquad C(C+4)\equiv0\pmod n,\qquad \gcd(C,n)\in\{P,Q\}.
\]
At one prime power $y=1$ and at the other $y=-1$. Thus even $C\bmod n$ suffices. For instance $n=77$ gives $y=34$, $C=66$, and $\gcd(66,77)=11$. Given the factors, CRT computes this coefficient in polynomial bit time. This makes the monic coefficient on the two-prime-power promise computationally equivalent to splitting that input. The familiar final gcd from two different square roots goes back to Rabin. The property specific to this polynomial is its selection of the even mixed root. [Rabin, MIT technical report](https://publications.csail.mit.edu/lcs/pubs/pdf/MIT-LCS-TR-212.pdf)

## Amplifying a slope with known prime powers

A coarse reading at $M,A$ is any integer or polynomial-bit rational within $cM$ of $[X]K_{M,c}$, where $c=(2A)^{-2}\bmod M$ in the odd convention. The corresponding error in $F_M(A)$ is at most one. The following deterministic reduction works with adversarial errors throughout.

For an odd target $n$ and a scale $B$ choose $t=\operatorname{bitlength}(B)+4$ and pairwise coprime odd prime powers $m_0,\ldots,m_t$ coprime to $n$, each at least $128(t+1)B$. Take successive distinct odd primes skipping divisors of $n$ and raise each to its first sufficient power. The largest prime used is polynomial in $\log n+t$, by the elementary bound on the size of the $j$th prime. Put $M=n\prod m_i$. For a unit $\alpha\bmod n$ and $d$ coprime to $m_0$ use
\[
A=\alpha M/n+d M/m_0+\sum_{i=1}^t M/m_i\pmod M.
\]
CRT and simultaneous sign reversal give exactly
\[
F_M(A)=\sum_{h\in H_n}\sum_{\epsilon\in\{\pm1\}^t}
 f\left(\frac{\alpha h}{n}+\frac d{m_0}+\sum_{i=1}^t\frac{\epsilon_i}{m_i}\right).
\]
In particular each sign copy has coefficient one. Their displacements have magnitude $<1/(128B)$.

For factoring take $B=n$. To read the sign function $g(u)=+1$ for $\{u\}<1/2$ and $-1$ otherwise at shift $s=k/n$, choose $d,d'$ just above $m_0(s+1/(8n))$ and $m_0(s+3/(8n))$ respectively, with $0\le k<n$. A ceiling and at most one increment give coprime numerators with displacement error at most $2/m_0$. Then $\Delta=(d'-d)/m_0\ge1/(8n)$. Every shifted point between the two samples lies strictly to the right of the original argument and before the next possible kink on the $1/(2n)$ grid. The right derivative of $f$ there is $-4g(\alpha h/n+s)$. Consequently
\[
F_M(A_d)-F_M(A_{d'})=4\Delta\,2^t\sum_h g(\alpha h/n+s).
\]
The total normalized error is at most two. Dividing by $4\Delta\,2^t$ and rounding recovers the signed count exactly.

For $0\le L<n$ let $R(L)=\#\{1\le h\le L:h^2=1\bmod n\}$. The binary expansion with terminating digits at dyadics gives $1-2\{v\}=\sum_{j\ge0}2^{-j-1}g(2^jv)$. Use the signed counts above with $\alpha=2^j\bmod n$ and $k=2^jL\bmod n$. Multiplying the series by $n/2$ and summing over $h$ gives $D(L)=nR(L)-HL$. Indeed $\sum h=nH/2$ by negation, and exactly $R(L)$ of the residues $h+L$ wrap. With $b=\operatorname{bitlength}(n)$ the first $2b+2$ terms give error at most $nH2^{-2b-3}<1/2$, so round to the integer $D(L)$. From $D(1)=n-H$ recover $H$. When $H\ge4$, bisect for the second root in $[2,n-2]$ and take its gcd after subtracting one.

Strip powers of two, recognize prime powers, and recursively split the other odd cofactors. Primality can use AKS in the bit bound. There are $O(b)$ split nodes with at most $O(b^2)$ coefficient calls each. Every queried modulus has $O(b^2)$ bits and all remaining computation takes polynomial bit time. Each coefficient has polynomial bit length since $|C|\le cM |H_M|/2$. This is an oracle reduction. The known prime powers create multiplicity, while the affine interval makes every copy contribute the same slope. Small bases raised to known powers suffice here. In the earlier quarter reduction a prime gate selected observations. The connection with Stepanov’s multiplicity idea is concrete in the equality above. All $2^t$ copies have identical derivatives while the two normalized errors stay bounded. The reduction itself is unconditional. [Earlier padded quarter reduction](../polylog_factoring_2026_11_27/padded-quarter-factor-periods.md) · [Comparison with the finite-field and theta-lift arguments](../polylog_factoring_2026_11_27/rh-multiplicity-transfer.md)

## Counting Subset Sum with one coarse reading on a fully factored input

Given positive binary weights $w_1,\dots,w_k$ of sum $S$ and $0\le T\le S$, append a marker of weight $|S-2T|$, allowing zero. Call the resulting list $v_1,\ldots,v_{k+1}$, and put $H=2^{k+1}$. Write $W=\sum_i\epsilon_i v_i$ for a signed total, counting all sign choices separately. The number $Z$ of zero signed totals is twice the number of subsets with total $T$. For the two possible marker signs the corresponding original targets are $T$ and $S-T$, which have equal counts by complementation. This also holds for a zero marker. Out-of-range inputs are handled directly.

Let $L=8(1+\sum v_i)$, $\beta=1/(8H)$ and $B=256H^2L$. Choose pairwise coprime odd prime powers $q_i\ge128(k+1)B$. Set $n=\prod q_i$ and choose a unit $u_i$ modulo $q_i$ within one of $q_iv_i/L$ by rounding down and incrementing if the base prime divides the result. Put $\alpha=\sum_i u_i n/q_i\bmod n$. CRT identifies the points $\alpha h/n$ with $W/L$ up to total circular error at most $1/(128B)$. This is the repository's existing signed packing for bounded quadratic congruences. [Earlier parsimonious construction](../../notes/floorhard_results.md#21-arbitrary-intervals) · [Manders and Adleman](https://doi.org/10.1016/0022-0000(78)90044-2)

Use the preceding auxiliary construction at scale $B$. Choose $d/m_0$ within $1/(8B)+2/m_0$ of $-\beta/L\bmod1$ by rounding upward from a displacement of $1/(8B)$. This is feasible since $\beta B/L=32H$. All three angle errors, including the dummy signs, sum to less than $1/B$. Normalize the single coarse read to $\widehat F_M$ and form
\[
V=\frac L4\left(H-\frac{\widehat F_M}{2^t}\right).
\]
The unperturbed target is $\sum_\epsilon |W-\beta|$, since $|W-\beta|/L<1/2$. The Lipschitz constant of $f$ is four, so
\[
\left|V-\sum_\epsilon |W-\beta|\right|
  \le LH/B+L/(4\,2^t)<\beta/4.
\]
Opposite nonzero integer totals contribute their original absolute values exactly in pairs. Each zero contributes $\beta$. Thus $\sum|W-\beta|=Q+\beta Z$, with $Q=\sum|W|$ integral and $0\le\beta Z\le1/8$. Round $V$ to recover $Q$, then round $(V-Q)/\beta$ to recover $Z$. Dividing by two gives the requested count.

This is a deterministic single-query reduction with polynomial bit time outside the read. The modulus, its complete factorization, and $A$ are constructed in polynomial bit time in $k+\log(S+1)$. Although $B$ is large, its bit length is $O(k+\log(S+1))$. Thus a deterministic evaluator achieving additive error $cM$ on all witnessed inputs would give polynomial-time exact algorithms for all #P counting functions. The earlier archive and Manders–Adleman encode the roots. The extra step here makes *one coarse scalar* retain an exact multiplicity in the fractional part of an absolute moment. Scaling $c$ permutes the signed monic coefficients, as shown in the [two-prime analysis](two-prime-coefficient.md). Thus the same hardness holds for approximating a monic coefficient at a variable witnessed square index to error $M$. A fixed monic index, or a bound of two on the number of distinct prime factors, changes the promise. [#SubsetSum completeness and references](https://archive.model.in.tum.de/um/bibdb/kiefer/16HK-IPL.pdf) · [Earlier two-query clipped decision construction](../polylog_factoring_2026_11_27/clipped-gap-subset-hardness.md)

## Checks and research boundary

On every unit for odd $3\le n\le153$, 4,796 comparisons matched the integer half-sum and the triangle formula. The monic gcd split all 33 moduli with two distinct prime divisors in that range and one 1024-bit control. Its large coefficient was computed using the known factors. The decoder passed 138 root-count checks with errors alternating between the two extremes. Full root enumeration checked padded reads for $15,45,105$ and an entire split of $15$. The one-read counting decoder matched 198 exhaustive subset counts, including duplicate weights, unattainable targets and 131-bit weights. For three additional cases, a separate meet-in-the-middle sum of the original signed integer coefficients covered all CRT roots on the padded modulus and used the opposite extremal reading error. These are checks of reductions.

Hiary's algorithm evaluates the weighted theta sum at an individual Fourier node. It supplies no corresponding coefficient extraction for this degree-below-$n$ remainder. Kowalski and Soundararajan prove equidistribution results for CRT sets averaged over moduli. The precision issue here occurs at a single chosen modulus. The single-query hardness result argues against a uniform scaled-coefficient evaluator over all moduli. A narrower target is a factor-free approximation on the original two-prime-power input, where the number of CRT signs stays fixed. [Hiary, Theorem 1.1](https://annals.math.princeton.edu/2011/174-2/p03) · [Kowalski and Soundararajan](https://people.math.ethz.ch/~kowalski/crt-sets.pdf) · [Precision sufficient on two prime powers](two-prime-coefficient.md)

Run the two standalone checkers from the repository root with its Python dependencies, setting PYTHONPATH to the root. The fixed-coefficient checker also uses NumPy to compare direct Fourier moments to exact integer sums.
