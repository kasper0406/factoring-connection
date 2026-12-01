# Factoring from the parity of a prefix of modular squares

For an odd positive integer $n>1$, write $[z]_n$ for its least nonnegative residue. Define, for a unit $c$ and $0\le L<n$,

$$
B_n(c,L)=\#\{1\le x\le (n-1)/2:\ 1\le[cx^2]_n\le L\}\pmod 2.
$$

**Theorem.** An exact evaluator for the single bit $B_n(1,L)$ gives a classical Las Vegas reduction of complete integer factoring to this problem. At each odd input with at least two distinct prime divisors, the reduction uses at most $192+\lceil\log_2 n\rceil$ expected queries, all at the current modulus with coefficient one. The ancillary bit cost is polynomial in $\log n$. A second version reads an entire factor of a squarefree semiprime from nonadaptive queries to a normalized parity. It suffices to use fractions with denominators at most twice the bit length plus two. Neither theorem supplies a polynomial-time evaluator for the parity.

The motivating multiplicity is the number of sign choices of a square root at the different prime powers. Folding by the global sign and taking parity kills every soluble output supported on two or more local components. A one-component output survives and discloses a divisor. This is an elementary way of retaining the same hidden information through cancellation. No hypothesis about zeros of $L$-functions is required for the randomized theorem. [Earlier multiplicity transfer](../polylog_factoring_2026_11_27/rh-multiplicity-transfer.md)

## Which outputs change parity?

Write $n=\prod_{i=1}^k P_i$, $P_i=p_i^{e_i}$ and $M_i=n/P_i$. At any positive output $z<n$, exactly half the complete roots occur in the input half, by pairing $x$ with $-x$. In the local ring modulo $p^e$, zero has $p^{\lfloor e/2\rfloor}$ roots. A nonzero soluble output of valuation $2t<e$ has $2p^t$ roots. Indeed, divide a root by $p^t$, solve a unit square modulo $p^{e-2t}$ by simple-root lifting, and choose the remaining $t$ digits freely. Odd nonzero valuations are insoluble. The CRT then shows that the half-root count is odd exactly when one component is nonzero and is a local square after dividing by $c$.

In particular, all jumps belong to disjoint grids $z=M_i b$, $1\le b<P_i$. At such an output the jump is one precisely when

$$
v_{p_i}(b)=2t,\qquad
\left(\frac{cM_i(b/p_i^{2t})}{p_i}\right)=1.
$$

Here $c^{-1}$ and $c$ have the same Legendre symbol. On an input with $k\ge2$, every jump therefore gives $1<\gcd(z,n)<n$. Excluding output zero in the definition matters for nonsquarefree inputs.

## At least one cutoff in 192 works

For every unit $c$ and $k\ge2$, at least $n/192$ of the $n$ cutoffs have $B_n(c,L)=1$. Put $S=\sum_i P_i$. The unit values of $b$ alone contribute exactly $\varphi(P_i)/2\ge P_i/3$ jumps on grid $i$. Every jump has an odd prefix at one of its two adjacent cutoffs, and each cutoff is adjacent to at most two jumps. This gives at least $S/6$ odd cutoffs, enough if $n<24S$.

Otherwise let $d=\lfloor n/(24S)\rfloor$ and $u=dS/n$, so $1/48\le u\le1/24$. Same-grid spacing is at least $n/\max_i P_i>2d$. For distinct grids $i,j$, extend each by its zero point. Their ordered differences modulo $n$ run once through all multiples of $n/(P_iP_j)$. Dividing by this step leaves the bijection $(a,b)\mapsto aP_j-bP_i\bmod P_iP_j$. The positive grids are disjoint. Thus among positive grid points the number of ordered pairs from different grids with nonzero circular distance at most $2d$ is at most

$$
\sum_{i\ne j}2\left\lfloor\frac{2d P_iP_j}{n}\right\rfloor
\ \le\ \frac{4d S^2}{n}.
$$

At least $S/3-4dS^2/n$ actual jumps have no other candidate within $2d$. Immediately before or after each isolated jump there are $d$ consecutive odd cutoffs. These intervals are disjoint, and every positive grid point is at distance at least $n/\max_i P_i$ from both ends $0,n$. The fraction of odd cutoffs is at least

$$
u(1/3-4u)\ge1/192,
$$

by checking the two endpoints of this concave quadratic. The same isolated jumps also give even cutoffs. The lower bound is deliberately conservative.

Draw independent uniform cutoffs until an odd one is found. The endpoints $0,L$ then have different bits. Bisect, each time keeping two endpoints with different bits. No monotonicity assumption is needed. At adjacent endpoints the upper endpoint is a jump, so its gcd with $n$ is a proper divisor. On a promised squarefree input $n\equiv3\pmod4$ the final cutoff already has odd parity, since exactly $(n-1)/2$ positive half-inputs have nonzero output. Bisection may start there deterministically. All random choices can be made by rejection sampling with expected $O(\log n)$ random bits per draw. The divisor is always verified.

For complete factorization, remove powers of two, use deterministic polynomial-time primality tests on leaves, test exact integer roots at all prime exponents up to the bit length, and recursively split a remaining composite. A composite perfect power can be processed by factoring its base and scaling the multiplicities. With $b=\lceil\log_2(n+1)\rceil$, there are at most $O(b)$ splits and $O(b^2)$ expected bit queries over the tree. All integers passed to the monic oracle have at most $b$ bits. If a query costs $T(b)$ for inputs of at most $b$ bits, total expected bit cost is $O(b^2 T(b))+\mathrm{poly}(b)$. The implementation uses FLINT's exact primality test. The polynomial ancillary bound can use AKS. [Agrawal, Kayal and Saxena](https://doi.org/10.4007/annals.2004.160.781)

## One convex quadratic inequality in two coordinates

For $h=1,\ldots,n$, let $C_n(h)$ count the integer points in

$$
1\le x\le(n-1)/2,\qquad 0\le y\le n,\qquad x^2\le ny+h-1 .
$$

For fixed $x$, the number of eligible $y$ is $n-\lfloor(x^2-h)/n\rfloor$. Consequently $B_n(1,L)=(C_n(L+1)-C_n(1))\bmod2$. The two floor values differ by one precisely when $1\le[x^2]_n\le L$. Thus an evaluator for parity of this single family of planar caps suffices. At each modulus the baseline is reusable. Only the right-hand side changes from one cutoff to another.

## Normalization exposes the binary digits of a factor

Let $R_n(c,L)=B_n(c,L)\oplus B_n(1,L)$. On grid $i$, multiplying by a local nonresidue toggles the jump at every $b$ of even valuation and nowhere else. Put $h=\lfloor L/M_i\rfloor<P_i$. The number of $b\le h$ of valuation $a$ is $\lfloor h/p_i^a\rfloor-\lfloor h/p_i^{a+1}\rfloor$. Summing over even $a$ and reducing modulo two gives

$$
R_n(c,L)=
\bigoplus_{i:(c/p_i)=-1}\ \bigoplus_{s=1}^{e_i}
\left(\left\lfloor\frac{L}{n/p_i^s}\right\rfloor\bmod2\right).
$$

In this formula $(c/p_i)$ denotes a Legendre symbol. In particular $(-1)^{R_n(c,L)}$ is a multiplicative character of $c$. Given the prime factorization, the normalized bit costs polynomially many bit operations, by modular exponentiation and integer division.

At $L_j=\lfloor n/2^j\rfloor$, $j\ge1$, the floor in the formula equals $\lfloor p_i^s/2^j\rfloor$. Thus these queries give the bits, at indices $j$, of the integer

$$W(c)=\bigoplus_{i:(c/p_i)=-1}\ \bigoplus_{s=1}^{e_i}p_i^s.$$

Its bit at index zero is $[(c/n)=-1]$, computed by the ordinary Jacobi algorithm. For $n=pq$ with distinct odd primes, any unit $c$ of Jacobi symbol $-1$ selects exactly one prime. The $b-1$ queries, all fixed in advance once $c$ is known, recover that prime. For example at $n=77,c=2$, the active prime is 11, the jump spacing is 7, and the bits from cutoffs $38,19,9,4$ are $1,0,1,0$. Together with the public low bit they give $1011_2=11$.

For general $k\ge2$, each local word $\bigoplus_{s=1}^{e_i}p_i^s$ has its highest bit at the highest bit of $P_i$. At the largest of these bit indices, the output is a nonempty XOR of independent fair local sign bits for a uniform unit. Hence with probability at least $1/2$ there is a nonzero dyadic bit above index zero. Sampling a nonunit already splits the input if sampled from $1,\ldots,n-1$. Try $\gcd(W,n)$ and, if necessary, bisect from zero to a dyadic cutoff with $R=1$. Every jump of $R$ also lies on one of the proper grids. This proves randomized polynomial-time equivalence between **normalized** evaluation and complete factoring. An optional deterministic reduction under Dirichlet GRH tries the small generators supplied by Bach. The character at the highest bit is nonprincipal, so at least one generator makes it negative. Only the choice of multiplier uses the hypothesis. [Bach](https://doi.org/10.1090/S0025-5718-1990-1023756-8)

## Linear query count with only small rational denominators

On a squarefree semiprime one can also recover the selected prime $p$ using $O(b)$ nonadaptive normalized queries, all at the original modulus and the same unit multiplier of Jacobi symbol $-1$. Every cutoff is of the form $\lfloor an/m\rfloor$ with $0<a<m\le 2b+2$. This avoids exponentially large denominators in a reciprocity approach.

For such a fraction the answer is $\lfloor ap/m\rfloor\bmod2$, because the selected grid has spacing $n/p$. Fix $m$ and $s=\lceil\log_2 m\rceil$. For $j=1,\ldots,s$, write $2^j=v_jm+a_j$ with $0\le a_j<m$. Since $p$ is odd, the queried bit XOR $(v_j\bmod2)$ gives $\lfloor 2^jp/m\rfloor\bmod2$. A zero numerator has public bit zero. These are the first $s$ fractional binary digits of $p/m$. Assemble them into $h=\lfloor 2^s(p\bmod m)/m\rfloor$. Then

$$p\bmod m=\left\lceil mh/2^s\right\rceil,$$

since the interval of possible residues has width $m/2^s\le1$ and its upper endpoint is excluded.

Put $B=2b+2$. For each prime up to $B$ take its largest power $m\le B$. Their product is $\operatorname{lcm}(1,\ldots,B)>n$. Indeed each binomial coefficient in row $B-1$ divides this lcm. The valuation at each prime is a sum of at most $\lfloor\log_p B\rfloor$ binary-valued floor differences in Legendre's factorial formula. The largest binomial coefficient in the row is at least $2^{B-1}/B>n$. Take successive pairwise coprime powers only until their product $M$ first exceeds $n$. Then $M\le nB$. The total number of nonadaptive queries is at most $\sum_m\lceil\log_2 m\rceil\le 2\log_2 M=O(b)$. Ordinary CRT recovers the unique $p<n$. All computation outside the oracle takes polynomial bit time. Previous work in this repository uses many small auxiliary orders and CRT for cyclotomic scores. Here an individual modular-square parity supplies the binary digit at each order. [Earlier small-order CRT decoder](../polylog_factoring_2026_11_27/cyclotomic-score-decoding.md)

Even the denominator three can distinguish inputs sharing any fixed public congruence. Let $c=-1$ and let $n=pq\equiv7\pmod{12}$ with distinct odd primes. The selected prime $p$ is $3\bmod4$. The sign $(-1)^{\lfloor p/3\rfloor}$ equals $(p/3)=(-3/p)$. Since $(-3/n)=1$, the other prime has the same $-3$ symbol. This one bit decides whether $-3$ has a square root modulo $n$ on this family. The residue pairs $(p,q)\equiv(7,1),(11,5)\pmod{12}$ give opposite answers. For any fixed public modulus $D$, choose a unit total class $T\equiv7\pmod{12}$ modulo $\operatorname{lcm}(12,D)$, lift each selected-prime class to a unit $u$, and use $T/u$ for its partner. Dirichlet's theorem gives prime pairs in both patterns with exactly the same $n\bmod D$. This excludes evaluation from that fixed congruence alone, while leaving algorithms that use the integer $n$ open. The lower-half sign on unit classes also appears in Pomerance and Ulmer's study of balanced subgroups. [Pomerance and Ulmer](https://arxiv.org/abs/1204.6705) · [Previous fixed-discriminant residuosity test](../../notes/floor8_results.md)

## Eliminate a unit multiplier without factorization

For coprime positive odd $m,d>1$ and $0\le K<md$ the jump formula gives

$$B_{md}(1,K)=B_m(d,\lfloor K/d\rfloor)\oplus B_d(m,\lfloor K/m\rfloor).$$

For a prime power dividing $m$, the grid on the left is the corresponding grid for $m$ scaled by $d$, and its local Legendre test gains precisely the factor $d$. The prime powers dividing $d$ account for the other summand. This proves the identity including repeated prime factors. Also $B_m(-c,L)=B_m(1,m-1)\oplus B_m(c,m-1-L)$, since changing sign reflects every positive residue and the count of nonzero outputs at full range is independent of $c$.

To compute $B_m(c,L)$ using monic queries, take a signed least residue of $c$, then divide out factors of four. Square scaling permutes the sign pairs of roots. If the residue $r$ is still even, it is $2\bmod4$. Of $(r+2m)/4,(r-2m)/4$ exactly one is odd, since their difference is the odd integer $m$. Use that one. It has absolute value at most $5m/8$ and represents the original square class. Reflect for the negative sign, costing at most one monic full-range query. With the resulting positive odd $d$, stop at $1$ or query $B_{md}(1,dL)$ and recurse for $B_d(m,\lfloor dL/m\rfloor)$. The modulus shrinks by a factor at most $5/8$ per nonterminal step. There are $O(\log m)$ monic queries of at most twice the original bit length.

The implementation preserves a common relative cutoff $0<t<1$ throughout. For a closed upper bound use $K=\lfloor mdt\rfloor$ in the padding law, so that the two smaller bounds are $\lfloor mt\rfloor$ and $\lfloor dt\rfloor$. For a strict upper bound use $K=\lceil mdt\rceil-1$, giving $\lceil mt\rceil-1$ and $\lceil dt\rceil-1$. Reflection changes $t$ to $1-t$ and interchanges strict and closed endpoints. Thus the small-denominator semiprime algorithm above can also use only coefficient-one queries on varying moduli. It uses $O(b^2)$ such queries, each at full range or at an open or closed rational cutoff of denominator at most $2b+2$. The largest queried modulus has at most $2b$ bits. For nonintegral dyadic fractions at odd moduli the two endpoint conventions agree. At the **original** modulus the monic dyadic cutoffs alone can all give zero, including for 21, 35 and 143.

## What the easy evaluations see

**Matched floors.** For $n=pq$ and $k=\lfloor L/p\rfloor=\lfloor L/q\rfloor$, let $\epsilon=(-1)^{((p-1)/2)((q-1)/2)}$. Both local lists contain precisely the positive indices $1,\ldots,k$ and $k<\min(p,q)$. The sign of the count of positive Legendre symbols in a list of length $k$ is $(-1)^k$ times the product of its symbols. Multiply the two signs and use quadratic reciprocity to get

$$(-1)^{B_n(c,L)}=\big((c/n)\epsilon\big)^k\,(k!/n).$$

In particular if $p<q<2p$ then $L=\lfloor\sqrt{2n}\rfloor$ has $k=1$, and $(-1)^{R_n(c,L)}=(c/n)$ is public. At the first dyadic cutoff on any squarefree odd $n$, $(-1)^{R_n(c,\lfloor n/2\rfloor)}=(c/n)(c^2/n)_4$, with Hittmeir’s rational fourth-power symbol. Indeed the bit selects precisely the nonresidue multipliers at primes $3\bmod4$. At primes $1\bmod4$, $c^2$ is a fourth power exactly when $c$ is a square. At primes $3\bmod4$ every square is a fourth power. Hittmeir relates evaluation of higher residue symbols to information about the factors. This identity supplies no general fast higher-bit evaluator. [Hittmeir](https://arxiv.org/abs/1604.07791)

**Raw local sums.** For $n=p$ prime, $(-1)^{B_p(1,L)}=(-1)^L(L!/p)$. More generally, on grid $i$ at valuation $2t$, put $h=\lfloor L/(M_i p_i^{2t})\rfloor$ and $a=h-\lfloor h/p_i\rfloor$. The sign of that contribution is $(-1)^a$ times the Legendre symbol of $(cM_i)^a(-1)^{\lfloor h/p_i\rfloor}(h\bmod p_i)!$ at $p_i$, by Wilson's theorem on complete blocks. This explains why the easy reverse reduction for $R$ does not establish the same reverse bound for $B$. Sun studies associated factorial signs and class numbers at special prime cutoffs. The fast interval-product algorithms of Bostan, Gaudry and Schost still have a power dependence on interval length in their general guarantee. [Sun](https://arxiv.org/abs/1809.07766) · [Bostan, Gaudry and Schost](https://specfun.inria.fr/bostan/publications/BoGaSc07.pdf)

**Complete Fourier probes.** Let $H_c(X)$ be the jump polynomial of $R$ over $\mathbb F_2[X]/(X^n-1)$, with zero coefficient at zero. Differencing the floor formula gives

$$H_c(X)=\sum_{i:(c/p_i)=-1}\sum_{s=1}^{e_i}\sum_{a=1}^{p_i^s-1}X^{a n/p_i^s}.$$

At a root of unity of exact order $d\mid n$ the innermost sum is one if $d\nmid n/p_i^s$ and zero otherwise. There are $v_{p_i}(d)$ qualifying exponents. The Fourier value is therefore $[(c/d)=-1]$, including $d=1$ with Jacobi symbol one. In particular $H_c$ is idempotent since $X^n-1$ is squarefree, and every primitive frequency returns the same public Jacobi bit. A supplied nontrivial proper order already divides $n$. For $n=pq$ and active prime $p$ the matrix of the translated kernel $H_c$ on $\mathbb Z/n$ (entries given by its coefficients at $x+y$) has rank $n-q$ in characteristic two. Exactly the $n-q$ Fourier characters nontrivial on the order-$p$ subgroup survive. Adding a coefficient one at zero instead gives rank $q$. These ranks restrict exact separated linear representations of the translation kernel. Other algorithms for an ordered prefix remain open.

The earlier small-prime block products are units when every chosen prime is coprime to $n$. Each individual product has zero jump in the present test. The input-only operation that still needs acceleration is summation over an ordered interval whose two hidden grids enter at different places.

## A weak predictor would suffice on a semiprime

Fix a unit $c$ with $(c/n)=-1$ on $n=pq$, and label the selected prime $p$. On a uniform cutoff $L\in\{0,\ldots,n-1\}$ the target is exactly $\lfloor L/q\rfloor\bmod2$. Suppose an algorithm taking only the public inputs predicts this bit with success at least $1/2+\eta$. Its signed expectation extends to $\mathbb Z/(2n)$ by changing sign under translation by $n$. The true sign extends in the same way since $p$ is odd. Their correlation is at least $2\eta$.

The true square wave has period $2q$. With normalized Fourier coefficients, only frequencies $hp$ for odd $h\bmod 2q$ survive. Their magnitudes are $1/(q|\sin(\pi h/(2q))|)\le1/|h|_{2q}$ by summing the two geometric series. In particular the squared tail above $K=\lceil 8/\eta^2\rceil$ is at most $2/K$. Trial-divide up to $K$ first, so both primes may now be assumed larger. Parseval and Cauchy–Schwarz leave at least $\eta$ of correlation on the first $K$ harmonics. Their absolute coefficients sum to at most $2(1+\log K)$. Some frequency $hp$ there has predictor coefficient of magnitude at least $\eta/(2(1+\log K))$. Its gcd with $n$ is exactly $p$ since $0<|h|<q$.

The repository's interval-energy search works on the public group of order $2n$, with independent samples for a randomized predictor, in time and queries polynomial in $\log n$ and $1/\eta$. Take gcds of all returned indices and repeat on unsuccessful verified attempts. This reduces factoring on the stated input to an inverse-polynomial prediction advantage on uniform cutoffs for the selected multiplier. The proof is conditional on the predictor's guarantee. [Fourier recovery algorithm and proof](../polylog_factoring_2026_11_27/quarter-fourier.md) · [Akavia, Goldwasser and Safra](https://www.cs.tau.ac.il/~safra/PapersAndTalks/hardcore.pdf)

## Literature screen and what remains open

The latest main-branch construction asks for a residue modulo $2n$ of a ten-coordinate count with a quadratic equation and uses Hensel rows. Earlier work in the repository already recovered the XOR of two hidden floor functions using mod-8 counts of a binary quadratic congruence. The fixed-root and quarter-window papers vary a root interval. Here the root interval is always the whole positive half and the output interval varies. The single coefficient-one parity, its constant density on arbitrary odd composites with distinct prime factors, and the dyadic prime-power word are the incremental conclusions of this checkpoint. [Main-branch residue construction](https://github.com/kasper0406/factoring-connection/blob/d9b8655aaf31945c5fa57fc629ee1b0081624e76/experiments/polylog_factoring_2026_11_28/modular-gap-residue.md) · [Earlier mod-8 floor reduction](../../notes/floor8_results.md) · [Bounded root and parabola audit](../../notes/floorhard_results.md)

Vallée's Two-Thirds Algorithm is especially close. It uses local counts in Farey intervals to sample an element with small modular square in polynomial time at output scale $n^{2/3}$. The sampling theorem controls the distribution of a single element. The present reduction needs the parity of the global count, including changes of just one. On balanced squarefree semiprimes with $L\asymp n^{2/3}$, even exactly uniform sampling of admissible half-roots gives a nonunit with probability $O(n^{-1/2})$. To see this, at most $\lfloor L/p\rfloor+\lfloor L/q\rfloor$ half-roots can have a positive nonunit output. Each such output has at most one half-root. The total number of eligible half-roots is $L/2+O(\sqrt n\log n)$. For the latter estimate complete the interval Fourier sum over all roots, bound a nonzero complete quadratic Gauss sum by $\sqrt{n\gcd(a,n)}$, and use the geometric-sum bound $n/(2|a|_n)$ for the interval. Grouping frequencies by divisors costs a factor at most $\sum_{d\mid n}d^{-1/2}\le4$. Halving the full root count is exact since output zero is excluded. A method exploiting correlations among local counts could still behave differently. [Vallée, §§3–4](https://www.academia.edu/143049934/Generation_of_elements_with_small_modular_squares_and_provably_fast_integer_factoring_algorithms) · [STOC paper](https://doi.org/10.1145/73007.73016)

Manders and Adleman prove hardness with variable bounded quadratic inputs. The per-input restriction here is stronger. Verkhovsky uses counts on quadratic and biquadratic modular equations for semiprimes. Jeřábek directly relates factoring to parity search classes and modular root extraction. None of these cited results gives an evaluator for the specified monic prefix. The recent multilevel-descent manuscript uses Euclidean recursions for **linear** floor sums inside a larger subexponential algorithm. The coefficient-elimination recursion above terminates at a monic **quadratic** floor sum. The unresolved step is to evaluate that endpoint in polynomial bit time, or to find a public predictor with the stated advantage for the normalized bit. [Manders and Adleman](https://doi.org/10.1016/0022-0000(78)90044-2) · [Verkhovsky](https://doi.org/10.4236/ijcns.2011.411083) · [Jeřábek](https://users.math.cas.cz/~jerabek/papers/factor.pdf) · [Multilevel descent manuscript](https://crypto.sjtu.edu.cn/factoring.pdf)

## Reproduction and observed sizes

Run the checker from the repository root with SymPy and python-flint installed.

```sh
python experiments/polylog_factoring_2026_11_28/check_half_square_prefix.py --limit 1501 --native --scale
```

The checker enumerated literal square histograms for every odd modulus through 1501. All 2,137,656 tested normalized prefix values, 2,834 complete dyadic words and 8,476 local factorial identities agreed. The minimum odd-prefix fraction among the 493 eligible moduli was $5/21$ at 21. All 1,972 seeded bisections gave a proper divisor. The coefficient-elimination routine agreed in 5,176 cases, with at most 11 monic queries on this sample. The checker also verified 635 common-fraction padding identities, 262 cyclotomic reductions, 899 literal planar-cap counts, 14,421 matched-floor cases, 216 quartic-symbol cases, and 1,505 complete factorizations using input-only parity tables. Both small-denominator implementations recovered the selected prime in 470 input-only tests, and 1,314 padding tests checked the permitted open and closed endpoints.

| Input | Proper divisor | Queries after constructing the table | Odd cutoffs |
|---:|---:|---:|---:|
| 500,131 | 647 | 22 | 252,110 |
| 8,697,541 | 3,517 | 25 | 4,424,813 |
| 15,030,229 | 3,847 | 24 | 7,643,650 |
| 107,811 | 81 | 14 | 54,172 |
| 47,515 | 1,105 | 15 | 26,752 |

Every table in this display was built from its modulus alone in $O(n)$ residue operations and $n$ bytes of table storage. A single monic query can instead be streamed with $O(\log n)$ working bits and $O(n\log n)$ bit operations using first differences. The larger reconstruction tests used **supplied prime factors** as the normalized-bit reference. On the 1,023-bit semiprime the decoder recovered the selected 512-bit prime from 1,022 dyadic queries plus the Jacobi bit. The small-denominator decoder recovered the same prime in 1,095 queries using denominators at most 2,048. That test verifies indexing and reconstruction at scale. [Oracle reductions and streamed reference](half_square_prefix.py) · [Independent checks](check_half_square_prefix.py)
