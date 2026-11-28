# Recovering factors from coarse cyclotomic measurements at small roots of unity

Let $n>1$ be given in binary, $L=\lceil\log_2(2n)\rceil$, and $\zeta_\ell=\exp(2\pi i/\ell)$. Write $y_\ell(a)=\log|\Phi_n(\zeta_\ell^a)|$. All auxiliary orders below are primes $\ell=O(L)$ coprime to $n$. The polynomial is specified by its index. Supplying its coefficients would already disclose its degree.

* For general $n$, constant root-mean-square absolute error in each vector of conjugate log magnitudes suffices to recover $J_2(n)$ deterministically. Complete factorization then takes expected polynomial bit time. Given the factors, the vectors can be computed deterministically in polynomial bit time, even for nonsquarefree $n$ with many prime divisors.
* For $n=pq$ with distinct primes, deterministic reconstruction can tolerate one percent arbitrary outliers per order. Alternatively, $O(L)$ binary comparisons in total suffice. Their thresholds, orders and frequencies can all be constructed before any answers arrive. Each comparison has a fixed ambiguity interval in the logarithm.
* An even weaker sufficient input is a bounded score with inverse-polynomial correlation averaged over auxiliary primes. [Weighted CRT recovery and bounds on input-only residue scores](cyclotomic-score-decoding.md)
* The missing operation is evaluating the comparisons, measurements, or a sufficiently correlated score from $n$. The results here give reductions with explicit precision. The companion note tests an ordinary Jacobi polynomial that can be accessed from the index. [Jacobi calculation and obstruction](fekete-rational-points.md)

## General integers

Use the group $G=(\mathbb Z/\ell)^\times/\{\pm1\}$, of size $m$. The even function $g(a)=\log|1-\zeta_\ell^a|$ is public. For the integer vector
$$
 h(c)=\sum_{\substack{d\mid n\\ [d]=c}}\mu(n/d)
$$
the Möbius product for $\Phi_n$ gives $y(a)=\sum_c h(c)g(ac)$ and $\sum_c h(c)=0$. In particular the full sum of the readings is zero for every $n$. Their variation over the embeddings carries the information.

Put $\lambda_\chi=\sum_{a\in G}g(a)\overline{\chi(a)}$. Every nonprincipal character of $G$ lifts to a nonprincipal primitive even character modulo $\ell$. The Fourier series for $\log|1-e^{it}|$, first with radial parameter $r<1$ and then $r\uparrow1$, gives $|\lambda_\chi|=\sqrt{\ell}\,|L(1,\chi)|/2$ by the Gauss sum identity. Conjugating the character does not change the magnitude at 1. Multiplicative Fourier inversion therefore recovers $h$ on the nonconstant modes, and sets its constant mode to zero. An additive error vector $e$ in the readings gives
$$
 \max_c|\Delta h(c)|\ \le\ B_\ell
 \left(m^{-1}\sum_a|e(a)|^2\right)^{1/2},\qquad
 B_\ell^2=\sum_{\chi\ne1}|\lambda_\chi|^{-2}
 =\frac4\ell\sum_{\substack{\chi\ne1\\ \chi(-1)=1}}|L(1,\chi)|^{-2}.
$$
Indeed, use Fourier coefficients normalized by $1/m$. Inverting each nonconstant mode divides by $\lambda_\chi$ up to reflection. Cauchy–Schwarz on the inverse sum and normalized Parseval give the displayed bound without a dimension loss.

Ng and Toma's unconditional equation (1.1), specialized to prime $\ell$, gives $B_\ell^2\to2\zeta(2)/\zeta(4)=30/\pi^2$. Their paper explains how Siegel's theorem absorbs the possible exceptional zero in this asymptotic. The same negative moment already controls the circular-unit dual basis in the work of Cramer, Ducas, Peikert and Regev. We use the mean-square norm across all characters. A bound on the smallest individual $L$-value alone would give a different precision estimate. [Ng and Toma, Theorem 1.2, (1.1), and §5](https://arxiv.org/pdf/2501.11316) · [Cramer et al.](https://eprint.iacr.org/2015/313)

Here is an effective order-selection rule despite the ineffective constant in the asymptotic. Enumerate primes $\ell\ge7$ in increasing order, omit divisors of $n$, and compute the public spectrum. Retain primes on which an interval calculation certifies $B_\ell<4$. For example, enclose each nonconstant complex eigenvalue with error at most $1/(100\ell^2)$, skip if any magnitude lower bound is below $1/8$, and use these lower bounds in the reciprocal-square sum. On all sufficiently large primes $B_\ell<2$, each magnitude is then larger than $1/2$, and the certified sum is less than 16. These finite sums need polynomially many bit operations in $\ell$. For every retained prime, absolute RMS error $1/10$ gives coordinate error below $0.4$. A numerical inversion error below $0.05$ still permits exact integer rounding.

Stop once the retained product exceeds $n^2$. The omitted divisors of $n$ cost at most $\log n$ in the log product. All sufficiently large primes pass the public test, so $\sum_{\ell\le x}\log\ell\sim x$ gives largest order $O(L)$ and $O(L^2)$ total readings. The running algorithm needs no value of an ineffective threshold. The kernel, Fourier matrix and spectrum may be computed by ordinary finite sums. We have $\|h\|_1\le2^{\omega(n)}\le n$, $|g(a)|=O(\log\ell)$, and a retained eigenvalue has magnitude at least $1/4$. Thus fixed-point evaluation with $O(\log n+\log\ell)$ bits after the binary point (with a sufficiently large constant) makes the numerical inversion error below $0.05$: multiplication, summation and division here amplify absolute rounding errors by at most a polynomial in $n,\ell$. Integer parts also need only $O(L+\log\ell)$ bits. This distinguishes accuracy of the observations from precision used internally.

The fold $c=[d]$ preserves $d^2\bmod\ell$. Therefore
$$
 \sum_c c^2 h(c)\equiv\sum_{d\mid n}\mu(n/d)d^2
 = J_2(n)=\prod_{p^e\parallel n}p^{2e-2}(p^2-1)\pmod\ell .
$$
CRT and $0<J_2(n)<n^2$ give the integer. Moreover $J_2(n)/\varphi(n)=\prod_{p^e\parallel n}p^{e-1}(p+1)$ is integral. Reuse $M=J_2(n)$ on every subfactor $v\mid n$, since $\varphi(v)\mid\varphi(n)$. Remove powers of two, split perfect powers by integer root tests, and recognize primes by deterministic polynomial-time primality testing. At an odd composite with two distinct prime factors, draw a uniform residue, first taking a gcd. On a unit write $M=2^st$ with $t$ odd, then compute the gcds of $a^{2^it}-1$ with $v$ by repeated squaring for $0\le i\le s$. For two distinct odd prime-power components, the first indices at which the powers become 1 are independent conditional on a unit. Each component is cyclic and its order has nontrivial 2-part, so the largest atom of its index distribution is at most $1/2$. Whenever the two indices differ a proper gcd occurs. Sampling nonzero residues discards the all-zero failure, and nonunits give an immediate split. At most $O(L)$ splits and expected $O(1)$ trials per split suffice. The power and gcd calculations have polynomial bit cost. This is the usual Miller splitting argument with a supplied exponent. [Miller](https://www.cs.cmu.edu/~glmiller/Publications/Papers/Mi76.pdf) · [Bach, Miller and Shallit on a related arithmetic-function reduction](https://doi.org/10.1137/0215083)

For the reverse direction write $b=n/\operatorname{rad}(n)$. In $\mathbb Z[G]$,
$$
 h=[b]\prod_{p\mid n}([p]-[1]).
$$
Start with the single coefficient at $[b]$ and for each supplied prime subtract the current vector from its translate by $[p]$. There are at most $L$ stages, $O(\ell)$ entries per stage and $O(L)$ bits per entry. Convolve with the public kernel at the precision just described. This avoids an output-size dependence on the number of divisors.

## Deterministic recovery on semiprimes, including outliers

For distinct primes $p,q$, take any $\ell\ge7$ coprime to $n=pq$. In $\mathbb Z[X]/(X^\ell-1)$ set
$$
 D(X)=(2-X^p-X^{-p})(2-X^q-X^{-q})=\sum_{u=0}^{\ell-1}d_uX^u.
$$
Its coefficient absolute sum is at most 16. $D(1)=0$, and for $1\le j<\ell$
$$
 D(\zeta_\ell^j)=|(1-\zeta_\ell^j)(1-\zeta_\ell^{jn})|^2\exp(-2y_\ell(j))\in[0,16].
$$
Use the known zero at $j=0$. Transform each other approximate log reading by this formula, clipping the result to $[0,16]$. Suppose at least 99% of the nonzero readings have absolute error at most $1/128$; the rest may be arbitrary. Each good transformed error is at most $16(\exp(1/64)-1)$ and each bad error at most 16 after clipping. Hence every inverse additive Fourier coefficient has error at most $16(\exp(1/64)-1)+0.16<0.42$. Round to recover all the integer coefficients including collisions of frequencies.

Substitute $X=\exp(T)$ through degree six over $\mathbb F_\ell$. This substitution respects $X^\ell=1$, and all six factorials are invertible. Since $2-e^{pT}-e^{-pT}=-p^2T^2-p^4T^4/12+O(T^6)$, one gets
$$
  \sum_u d_u u^6=60n^2(p^2+q^2)\pmod\ell .
$$
Consequently the data determine $(p+q)^2\bmod\ell$. CRT over primes whose product exceeds $n^2$ recovers the exact square, because $p+q\le n$ here. Two integer square roots and the quadratic formula produce the factors. All orders, conjugates and bit precisions are polynomial in $L$; clipped evaluation can cap large exponents before exponentiating.

## Only a linear number of constant-gap bits

For each $\ell$ there are at most $\ell-1$ candidate local pairs $(u,v)$ with $v=n/u\bmod\ell$. Give a candidate the label $(u+v)^2\bmod\ell$. Write $D_i$ for its public candidate polynomial of the above form. Unequal labels imply different integer coefficient vectors by the sixth-moment identity. Thus Parseval gives
$$
  \ell^{-1}\sum_j |D_i(\zeta_\ell^j)-D_k(\zeta_\ell^j)|^2\ge1
$$
for any unequal-label pair. Their values lie in $[0,16]$. At least $(1-1/4)/(256-1/4)$ of the frequencies have difference at least $1/2$. On each such frequency there is a threshold $t\in\{1/8,2/8,\ldots,127/8\}$ with the two values on opposite sides and both strictly more than $1/8$ from $t$. The zero frequency never separates a pair.

Among all $(j,t)$ some test therefore separates a fixed positive fraction of the current unequal-label pairs. Construct a list greedily, deleting the pairs separated by each chosen test. Initially there are fewer than $\ell^2$ pairs, so $O(\log\ell)$ tests suffice. The construction depends only on $(n\bmod\ell,\ell)$. Candidate comparisons with $t\pm1/8$ are signs of real algebraic numbers in the degree-$\ell-1$ cyclotomic field, computable in polynomial time in $\ell$ by exact univariate polynomial arithmetic and real root isolation. For instance use the real generator $2\cos(2\pi/\ell)$ and the recurrence for $2\cos(2\pi k/\ell)$; the relevant polynomial degrees and coefficient bit lengths are $O(\ell)$.

Request for each test the sign of $D(\zeta_\ell^j)-t$, allowing either bit within distance $1/8$ of $t$. Retain every candidate consistent with the answers outside this band. The true candidate survives, and every surviving pair has the same label. Equivalently request comparisons of the log reading with the public threshold
$$
  \tfrac12\log\bigl(|(1-\zeta_\ell^j)(1-\zeta_\ell^{jn})|^2/t\bigr)
$$
with reversed sign. When the $D$-value is more than $1/8$ from $t$, the log separation is at least $1/256$, by the mean value theorem on $(0,16]$. Hence a log comparator allowed arbitrary answers at distance at most $1/512$ suffices, with slack for threshold approximation. Enumerate coprime primes until their product first exceeds $n^2$. The sum of their logarithms is $O(L)$, including the last prime. This proves the total $O(L)$ bit count and deterministic polynomial bit cost of the reduction. It also specifies a smaller task for a prospective evaluator than reconstructing an entire vector for each order.

## Literature, checks and remaining gap

Bzdęga, Herrera-Poyatos and Moree give a character formula for $\Phi_n$ at roots of unity involving the prime divisors of its index. Herrera-Poyatos and Moree relate cyclotomic derivatives to Jordan totients. Ng and Toma analyze the inverse $L$-moment and its use in known circular-unit rounding. These ingredients predate this checkpoint. The transfer here uses the integer divisor vector of an unknown index and recovers $J_2(n)$ at small auxiliary orders. The earlier repository log-ratio test used order comparable with $n$ and precision $n^{-3/2}$. A separate repository calculation already used $J_2$ for semiprimes. The primary literature screen found no algorithm for the required constant-gap comparisons in binary-index polynomial time. [Values at roots of unity](https://arxiv.org/abs/1611.06783) · [Cyclotomic derivatives](https://arxiv.org/abs/1805.05207) · [Previous log-ratio calculation](cyclotomic-local-log.md) · [Earlier Jordan-totient direction](quartic-collision-mean.md)

There is a direct limitation on inward radial approximation. For balanced $p,q\ge X$ and $|z|=r<1$, the semiprime product implies
$$
 \big|\log|\Phi_{pq}(z)|-\log|1-z|\big|\le 3r^X/(1-r^X).
$$
For $r\le1-1/\operatorname{poly}(\log n)$ this correction is smaller than $2^{-(\log n)^A}$ for every fixed $A$, asymptotically. Taylor coefficients of $\log\Phi_n(z)$ below degree $\min(p,q)$ likewise coincide with those of $\log(1-z)$. Approaching the boundary through those short ordinary Taylor data gives a common value, even when the two true boundary values differ by a constant.

The checker compared 95 readings with direct dense polynomial evaluation, recovered $J_2$ for 154 integers across 606 prime blocks with injected RMS error $0.12$, and completely factored each of those integers from the recovered exponent. On seven semiprimes, a second decoder recovered the factors across 34 blocks, each containing a corrupted reading. An exhaustive local check for every nonzero public residue at auxiliary primes from 7 through 37 found at most four gap comparisons per block. These are finite floating-point checks; the proofs specify precision and margins independently. A public evaluator satisfying one of the promises above remains open. [Reproduction script](check_cyclotomic_small_roots.py)
