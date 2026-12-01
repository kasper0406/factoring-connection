# Recovering a unitary divisor from modular-square counts at small rational cutoffs

Let $n$ be odd, $b$ its bit length, and $c$ a unit. Write $n=\prod p^{e_p}$. Using one fixed multiplier $c$ and nonadaptive normalized modular-square parity queries on the **original modulus**, we can recover the exact integer

$$D_n(c)=\prod_{p\mid n:\ (c/p)=-1}p^{e_p}.$$

All cutoffs are fractions with denominators $O(b^6)$, for the elementary CRT construction. A lattice decoder lowers this to $O(b^4)$ and tolerates incorrect auxiliary blocks. Both the number of queries and the ancillary bit cost are polynomial in $b$. The reconstruction includes repeated prime factors and uses neither GRH nor a supplied factorization. Choosing random $c$ then gives a Las Vegas reduction for complete integer factoring. This experiment uses a direct scan for input-only parity. A later exact tangent evaluator handles the monic case in $O(n^{2/3}\operatorname{poly}(b))$ bit operations. [Tangent evaluator and proof](tangent-square-prefix.md)

The previous small-denominator theorem reads a single selected prime from a semiprime. With several prime divisors, the same bit contains an XOR of many floors. The new step is an exact binary linear combination of rational cutoffs that counts selected **prime powers in individual squared residue classes**, modulo two. A power-of-two shift repairs the unshifted matrix even when a classical relative class number is even. [Previous square-prefix theorem](../polylog_factoring_2026_11_28/half-square-prefix.md) · [Earlier hidden-conductor and quadratic-residuosity audit](../../notes/qrp_conductor_nov26.md)

## The parity oracle

Let $B_n(c,L)$ count, modulo two, the $1\le x\le(n-1)/2$ with $1\le[cx^2]_n\le L$. The normalized query at $0\le t<1$ is

$$R_c(t)=B_n(c,\lfloor nt\rfloor)\oplus B_n(1,\lfloor nt\rfloor)
=\sum_{u\in S_c}\lfloor tu\rfloor\pmod2,\qquad
S_c=\{p^s:(c/p)=-1,\ 1\le s\le e_p\}.$$

Indeed a nonzero output of odd half-multiplicity has exactly one live CRT component. On the grid belonging to $p^{e_p}$, changing the local Legendre sign toggles precisely the indices of even $p$-adic valuation. Counting these indices gives the sum of floors above. The cutoff identity follows since $n/u$ is an integer. The members of $S_c$ are distinct positive odd integers, and their total parity is the public bit $[(c/n)=-1]$. This lets us evaluate the same floor expression at $t+k$ by correcting with $k$ times the public bit.

## Recover squared residue classes from half intervals

Fix an auxiliary prime $\ell\equiv3\pmod4$ coprime to $n$. The desired bit at $z$ is

$$K_\ell(z)=\#\{u\in S_c:u^2\equiv z\pmod\ell\}\pmod2.$$

More generally the argument works for any multiset of odd integers coprime to $\ell$ with known total parity. Choose the least power of two $A>2\ell$, so $A\le4\ell$, and put $m=A\ell$. For $1\le s<m/2$ request $R_c(2s/m)$. These are the parities of the upper-half tests $[\{su/m\}\ge1/2]$, where braces denote fractional part. The test at $s=0$ is zero, the one at $s=m/2$ is one on every unit, and the tests at $s$ and $m-s$ are complementary away from these boundaries.

Consider the binary matrix with one column per unit $u$ modulo $m$, one row per such test, and an additional all-ones row. **Its row space contains the indicator of each squared residue class modulo $\ell$.** Thus the XORs needed to evaluate all $K_\ell(z)$ can be compiled from $\ell$ alone.

Here is the row-space proof. Use the equivalent grid of tests

$$F(x,j)=[\{x/\ell+j/A\}\ge1/2],\qquad x\in(\mathbb Z/\ell)^\times,\quad j\in\mathbb Z/A.$$

Every grid point gives an available row since $x/\ell+j/A$ is a fraction of denominator $m$. Each unit $u$ acts by the permutation $T_u F(x,j)=F(ux,uj)$. A vector of column coefficients $v_u\in\mathbb F_2$ in the matrix kernel gives $JF=0$ with $J=\sum_u v_u T_u$. Pick a power of two $E\ge2$ divisible by the exponent of $(\mathbb Z/A)^\times$, for example $E=A$. The permutations commute. Frobenius in characteristic two gives

$$0=J^E F(x,j)=\sum_u v_u F(u^E x,j).$$

The second coordinate is now independent of $u$. As $j/A$ varies around the circle, the breakpoints of $F(x,j)$ occur at $-x/\ell$ and $1/2-x/\ell$. For distinct unit $x$ all these breakpoints are distinct and at least $1/(2\ell)$ apart. None lies at a phase-grid endpoint since $\ell$ is coprime to $A$ and $x$ is nonzero. Choose two consecutive phase-grid points straddling $-1/\ell$. Between the two readings **only the entry $x=1$ changes**. Their difference in the last equation gives $\sum_{u:u^Ex=1}v_u=0$ for every unit $x$. Because $(\ell-1)/2$ is odd, the fibers of $u\mapsto u^E$ modulo $\ell$ are exactly the fibers of $u\mapsto u^2$. Each desired indicator annihilates the kernel, proving the claim.

The argument is an existence proof for binary linear combinations and also gives a finite verified compiler. Construct the matrix, reduce its rows over $\mathbb F_2$ while carrying the input row labels, and reduce every desired indicator against the same basis. A compiler can try smaller $A=1,2,4,\ldots$ and accept the first successful exact row-space check. Its worst-case matrix has $O(\ell^2)$ rows and columns. Straight elimination takes $O(\ell^6)$ binary row-entry operations and polynomial space. The work to construct row entries also has polynomial bit cost. The public preprocessing uses no factor of $n$ and can be shared across inputs.

## Recover the integer despite modular collisions

Let $s=|S_c|\le b$ and $V=\prod_{u\in S_c}u^2$, including the empty product. Then

$$\log_2 V=\sum_{p\text{ selected}} e_p(e_p+1)\log_2 p < B,\qquad B=b(b+1).$$

The gcd of $V$ with $n$ is exactly $D_n(c)$. With $\Delta=\prod_{u<v\,\in S_c}|u^2-v^2|$, we have $\log_2\Delta\le(b-1)B$ since $|u^2-v^2|\le u^2v^2$. Empty products cause no exception. At any prime not dividing $n\Delta$, the observed support of $K_\ell$ has size exactly $s$, and the product of that support is $V\bmod\ell$. At a collision the support size strictly decreases. There are no false extra classes.

Enumerate successive $\ell\equiv3\pmod4$, skipping divisors of $n$, until their product exceeds $2^{bB+1}$. The product of the collision-free primes then exceeds $2^B$. Keep the blocks of largest observed support size and apply ordinary CRT just to their support products. This yields $V$ uniquely, hence the desired gcd. The implementation maintains the CRT value incrementally and resets it whenever the maximum size increases. An optional factoring mode returns an earlier verified proper gcd even when the CRT modulus is still too small to certify $D_n(c)$ itself.

The prime number theorem in the fixed progression $3\bmod4$ yields maximum auxiliary prime $Y=O(b^3)$. The log weight of the skipped divisors of $n$ is at most $b$. Enumerating the primes, checking coprimality and setting the stopping point all use only $n$. All queries are fixed by $n,c$ in the full reconstruction. Each denominator is at most $4Y^2=O(b^6)$ and each largest-cutoff integer has at most $b$ bits. There are $O(Y^3)$ queries by summing the $O(\ell^2)$ row bound. The CRT operands have polynomial bit length even with the final prime overshoot. Classical elimination, CRT and gcd therefore give polynomial ancillary bit complexity. [Fixed-progression prime bounds](https://arxiv.org/abs/1802.00085)

For at least two distinct prime divisors, a uniform unit independently selects each divisor with probability one half. The chance of a proper nonempty selection is $1-2^{1-k}\ge1/2$ for $k$ distinct primes. A random nonunit in $1,\ldots,n-1$ already yields a proper gcd. Strip powers of two, use polynomial-time primality and perfect-power tests, and recurse on verified splits to obtain complete factorization in expected polynomial bit time **relative to the parity oracle**. Conversely the supplied prime factorization evaluates $R_c(t)$ in polynomial bit time by the floor formula. If only coefficient-one queries are available on variable moduli, the earlier coprime-padding recursion uses $O(b)$ of them per normalized query, keeps the rational denominator, and permits strict or closed endpoints. [Reciprocity and endpoint proof](../polylog_factoring_2026_11_28/half-square-prefix.md#eliminate-a-unit-multiplier-without-factorization)

Unlabelled CRT has established reconstruction algorithms when several residues at each modulus are supplied. Here the observations initially consist of overlapping half intervals modulo two. The row-space calculation obtains the residue sets, and the strict support-size drop handles repeated residue collisions before a single integer CRT. [Xia and Liu, generalized CRT](https://www.eecis.udel.edu/~xxia/xia_GCRT.pdf)

## Smaller denominators and corrupted auxiliary blocks

A second decoder uses maximum denominator **$O(b^4)$** and still recovers $D_n(c)$ when whole auxiliary blocks of at most one quarter of the total logarithmic weight are wrong. It asks for the same class-parity measurements. The guarantee is about complete auxiliary blocks after combining their rational queries.

Take successive eligible primes until $W=\sum_\ell\log_2\ell\ge32b^2$. This time $Y=O(b^2)$. For each prime let $T_\ell$ be its support list, discarding a reported list longer than $b$. For any selected prime $p$, the target $x=p^2\le n^2$ is present at all correct blocks except possibly when $p^2\equiv u^2\bmod\ell$ for another $u\in S_c$. The total log weight of these possible exceptions is at most

$$
\log_2\prod_{u\ne p}|p^2-u^2|
\le 2(s-1)\log_2 p+\log_2 V\le4b^2.
$$

Construct a nonzero integer polynomial $P$ vanishing modulo $\ell$ on every listed residue. Put $K=n^2$, $d=8b$, $M=\prod\ell$. Sort each list and pad it with zeros. Let $r_j$ be the CRT lift of its $j$-th entry across all primes. At degree $j$, take the row polynomial

$$
\left(\prod_{\ell:\ |T_\ell|>j}\ell\right)\prod_{i=1}^j(X-r_i).
$$

The lift is zero beyond the largest local size. Each row satisfies every list constraint, either through its leading multiplier or its factors. Reduce the lower coefficients modulo $M$, scale the column at degree $i$ by $K^i$, and apply LLL to the triangular lattice in degrees $0,\ldots,d$. Its log-determinant is at most $d(d+1)\log_2 K/2+bW$. For $0\le x\le K$ the resulting polynomial obeys, whenever $P(x)\ne0$,

$$\log_2|P(x)|\le d/4+\tfrac12\log_2(d+1)+\tfrac d2\log_2 K+bW/(d+1)\le10b^2+W/8.$$

For a selected $p$ the log of the known divisor of $P(p^2)$ is at least $3W/4-4b^2$, strictly larger. Hence $P(p^2)=0$ over the integers for **every selected prime**. Enumerate integer roots, retain exact squares of primes that divide $n$ and have $(c/p)=-1$, and divide $n$ repeatedly at each retained prime to recover its multiplicity. This verifies and filters all recovered factors. The matrix has dimension $8b+1$, entry bit lengths polynomial in $b$, and there are $O(Y^3)$ initial parity queries. Integer polynomial factorization, primality and LLL are polynomial-bit operations. The choice of $c$ and complete recursion work as above. This version directly addresses collisions at one target prime without needing an auxiliary prime to separate every power simultaneously. [Guruswami, Sahai and Sudan, CRT decoding](https://people.csail.mit.edu/madhu/papers/2000/gss-conf.pdf) · [Earlier weighted CRT implementation and literature screen](../polylog_factoring_2026_11_27/cyclotomic-score-decoding.md) · [Lenstra, Lenstra and Lovász](https://doi.org/10.1007/BF01457454)

The lattice actually returns every selected prime with its exponent, even when $D_n(c)=n$. This allows complete factorization with all oracle queries on the original odd part. Draw $\lceil\log_2(2b)\rceil$ independent uniform units and issue their prescribed rational queries in one batch. Each prime is missed with probability at most $1/(2b)$. By a union bound all prime factors appear with probability at least one half. Verify primality and the full product and repeat a batch only if necessary. The expected number of batches is at most two. Uniform-unit rejection costs polynomial expected time since $\varphi(n)/n=\prod_i(1-1/p_i)\ge1/(k+1)$ for $k$ distinct primes ordered increasingly. Powers of two are removed first. This version needs no oracle queries on the factors and no prior squarefree decomposition. The implementation uses deterministic trial division at the small auxiliary orders and FLINT's exact primality routine on recovered roots. The polynomial-bit proof may use AKS on those roots. [Agrawal, Kayal and Saxena](https://doi.org/10.4007/annals.2004.160.781)

## Why the unshifted half interval sometimes loses information

For $\ell\equiv3\pmod4$, the compiler with $A=1$ recovers **all** the squared buckets of arbitrary unit histograms with known total parity exactly when the relative class number $h^-_\ell$ of $\mathbb Q(\zeta_\ell)$ is odd. The determinant connection is classical. Hazama and Schwarz connect Demjanenko matrices with relative class numbers and their 2-divisibility. The application here is to identify exactly when the unshifted readout fails and to repair it with bounded phase shifts for every auxiliary prime. [Hazama](https://www.sciencedirect.com/science/article/pii/0022314X9090147J) · [Schwarz](https://doi.org/10.1007/BF01199101)

Put $h=(\ell-1)/2$ and let $H$ be the quadratic residues modulo $\ell$. Every unit pair $\{x,-x\}$ has one representative in $H$. On $H$ put $f(x)=[x>\ell/2]$ in least positive representatives. With $A=1$ the observations are the multiplicative convolution of $f$ with the paired histogram, up to reversal and one unknown constant. The constant comes from the negative representatives since $f(-x)=1+f(x)$. It can be changed by adding both members of one pair without changing the paired histogram. The public total fixes the trivial component. As $h$ is odd, the remaining convolution is invertible modulo two exactly when its integer determinant on the nontrivial components is odd. In generator coordinates $g$ for $H$, this determinant, up to sign, is the resultant of $1+X+\cdots+X^{h-1}$ and $\sum_{j=0}^{h-1}f(g^j)X^j$.

For a nontrivial complex character $\psi$ of $H$, extend it evenly to all units and multiply by the Legendre character $\eta$ to give an odd character $\chi$. Pairing $x,-x$ gives

$$\sum_{x\in H} f(x)\psi(x)=-\tfrac12\sum_{1\le a\le h}\chi(a)
=\tfrac12(2-\overline\chi(2))B_{1,\chi},\qquad
B_{1,\chi}=\ell^{-1}\sum_{a=1}^{\ell-1}a\chi(a).$$

The second identity follows by multiplying the residues in the last sum by two. These are all the nonquadratic odd characters. The product of the factors $2-\overline\chi(2)$ is odd at every prime above two, as each character value is a unit there. For $\ell>3$, the relative class number formula $h^-_\ell=2\ell\prod_{\chi\text{ odd}}(-B_{1,\chi}/2)$ and $-B_{1,\eta}=h(-\ell)$ give the asserted parity since $h(-\ell)$ is odd by genus theory. The case $\ell=3$ has one paired bucket and follows immediately. These calculations concern the universal linear readout. The shifted proof above avoids any assumption about the prevalence of odd relative class numbers. [Relative class number and parity formulas](https://doi.org/10.1017/S0027763000006152) · [Half-interval characters in a related complex setting](https://arxiv.org/abs/1204.6705)

As a check, if $o$ is the order of the class of $2$ modulo signs in $H$, the product of the correcting factors is $(2^o-\eta(2))^{h/o}/(2-\eta(2))$. The checker computes both the integer determinant and the entire Bernoulli product independently as integer resultants. Of the auxiliary primes through 359, the unshifted matrix failed exactly at 163, 239 and 311. Their relative class numbers have 2-adic valuations 2, 6 and 10. The compiler recovered every squared bucket using $A=8$ in all three cases.

## Screening input-only signals

At the original denominator three, for a semiprime $n=pq$ coprime to 6, the full map $c\mapsto R_c(1/3)$ is explicit in local characters. Precisely the primes $5\bmod6$ contribute their nonresidue bit. If $(-3/n)=-1$, exactly one contributes, so the map returns the designated local Legendre character. Conversely ordinary quadratic residuosity on Jacobi-positive units simulates this character. For a Jacobi-negative unit first multiply by $-3$ to make its Jacobi symbol positive, then reverse the result. If $(-3/n)=1$, both primes have the same type and the map is either identically zero or the ordinary Jacobi bit. Distinguishing these two cases is exactly deciding whether $-3$ is a square modulo $n$. This recovers the earlier example on $n\equiv7\pmod{12}$ and locates the precise obstacle to a fixed-reciprocity formula. The prior repository already records the equivalence of a designated local character and quadratic residuosity on semiprimes. [Conductor audit](../../notes/qrp_conductor_nov26.md) · [Hittmeir’s higher-symbol reductions](https://arxiv.org/abs/1604.07791)

The first auxiliary prime with several squared buckets is seven. On $n=pq\equiv2\bmod3$ use $c=-3$, so the prime $p\equiv2\bmod3$ is selected. Its squared bucket modulo seven has three possibilities. Even if a finite, fixed list of quadratic-symbol values at **both** hidden primes is supplied, and $n$ is given modulo a fixed integer, all three possibilities occur on the same transcript. To see this, include $3,7,8$, the public modulus and all the finitely many character conductors in a common modulus $M$. Fix unit classes for $p,q$ with the required types modulo three. Multiply the first class by a square unit $v$ and the second by $v^{-1}$, choosing $v$ trivial away from seven and varying over all squares modulo seven. Every supplied quadratic sign and the product class remain fixed. Squaring permutes the group of order three, so $p^2$ ranges over all the squared buckets. Dirichlet's theorem realizes each pair of classes by distinct primes. This applies only to the fixed list as the input varies. The same argument works for any fixed $\ell\equiv3\bmod4$, $\ell>3$, using its odd-order square subgroup. Public Eisenstein Jacobi evaluation has already been implemented in this repository. A fixed rational-ideal character gives the product of the local characters, while the required quantity is the value at the marked prime. [Prior Eisenstein computation](../polylog_factoring_2026_11_27/eisenstein-torus-labels.md) · [Bach and Sandlund](https://arxiv.org/abs/1807.07719)

On the subfamily $n\equiv1\bmod7$, asking whether the selected squared residue is one is exactly the repository's earlier conductor-seven split/inert decision. The cyclic cubic field is $\mathbb Q(\zeta_7)^+$, with defining polynomial $X^3+X^2-2X-1$. Its discriminant is $49$, and its Minkowski bound $6\sqrt{49}/27<2$ gives class number one. Thus a squarefree $n$ in this family is an integral norm from this fixed field exactly when both primes split. An inert prime requires norm valuation divisible by three, and a split prime admits a principal ideal of norm that prime. The remaining distinction between the two nonidentity squared residues designates one of the two inverse Frobenius classes. The earlier audit had already tested continued fractions and norm-Jacobi statistics for the split/inert decision. [Existing conductor-seven target and experiments](../../notes/hidclass_results.md) · [Field data](https://www.lmfdb.org/NumberField/3.3.49.1)

There is a calibration for predictors on one auxiliary prime. On a semiprime choose a Jacobi-negative scale and let $p$ be the selected prime. On $U=(\mathbb Z/2\ell)^\times$ the exact sign at numerator $a$ is $g(ap)$ with $g(a)=(-1)^{\lfloor a/\ell\rfloor}$. At $a\ge\ell$ the known integer part is folded back into the query. Normalize all multiplicative Fourier transforms by $|U|$. Among all complex score tables $|S(a)|\le1$ independent of $p$, the largest attainable **minimum absolute correlation** over $p\in U$ is exactly $\max_\chi|\widehat g(\chi)|$. Parseval bounds the squared mean correlation over $p$ by $\max|\widehat g|^2\,\mathbb E|S|^2$. Taking a maximizing character as $S$ attains equality at every $p$. Only the $(\ell-1)/2$ odd characters can contribute, giving an unconditional native amplitude of at least $\sqrt{2/(\ell-1)}$. The standard incomplete character bound gives $O(\log\ell/\sqrt\ell)$, since the sum over odd representatives below $\ell$ reduces to a half-interval character sum at the prime modulus. Every candidate has exactly the same correlation magnitude for the maximizing character. The relative phase would carry information, but computing it against the unknown target requires additional input. [Pomerance and Ulmer](https://arxiv.org/abs/1204.6705) · [Primary bounds for incomplete character sums](https://doi.org/10.4171/RMI/1328)

To test a score using the full binary input, take $(\lfloor\sqrt{an/(2\ell)}\rfloor/n)$ at the odd unit numerators. This is computed by integer square root and Jacobi evaluation. For each block form the correlation $C(r)$ with every possible $g(ar)$, and report $(\ell-1)|C(p)|^2/\sum_r|C(r)|^2$, assigning zero to a zero denominator. A uniform candidate has mean one in any nonzero block. On 16 semiprimes at each target size, with one factor $3\bmod4$, the other $1\bmod4$, and $c=-1$, the observed means over 336 blocks per size were 1.02606, 0.99266 and 0.99882 at 32, 64 and 128 target bits. This sample showed no consistent excess weight at the correct factor. The earlier score audit studied a cyclotomic target and additive frequencies. The present control measures multiplicative half-interval correlations on the exact rational thresholds. [Prior score audit](../polylog_factoring_2026_11_27/cyclotomic-score-decoding.md)

## Verification and remaining evaluation cost

Run the checker with NumPy, SymPy and python-flint installed.

```sh
python experiments/polylog_factoring_2026_11_29/check_rational_square_buckets.py --native --scale
```

There were 2,608 comparisons of the compiled squared buckets with literal half-square tables on odd inputs through 301. Independent class-number products agreed in all 36 nontrivial cases checked through 359. Ten full-bound unitary-divisor reconstructions using literal tables included empty selections, prime powers and repeated factors. On $45=3^2\cdot5$, scales $7,11,19$ returned $5,9,1$ respectively. On proof-budget lattice fixtures the correct selected factors also survived changing 24.99% of the logarithmic block weight at 15 and 24.37% at 45. Complete-factorization checks used the original odd part on even and odd fixtures.

| Input | Public scale | Verified divisor | Normalized parity calls before split | Largest denominator supplied |
|---:|---:|---:|---:|---:|
| 1,050,703 | 2 | 10,201 | 149 | 67 |
| 1,113,121 | 2 | 10,807 | 87 | 47 |
| 500,131 | 2 | 773 | 43 | 31 |
| 8,697,541 | 2 | 3,517 | 64 | 43 |
| 15,030,229 | 2 | 3,907 | 64 | 43 |

For this table the code used only $n$ and scale two. Constructing the literal reference and scaled parity tables took $O(n)$ residue operations and $O(n)$ bytes. Each normalized query then used the two tables. Early verified gcds can occur before the integer CRT product certifies the full selected unitary divisor. The larger tests used supplied factors to generate reference parity readings. On the 1,023-bit semiprime this decoder returned a 512-bit prime after 44,814 normalized queries, with largest unreduced denominator 22,384. That verifies the extraction with large integers. The missing native operation is evaluating the rational-cutoff bits, or obtaining sufficiently many correct squared-residue lists without making those queries. [Compiler and decoders](rational_square_buckets.py) · [Checker and score experiment](check_rational_square_buckets.py)
