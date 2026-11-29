# Reading a prime factor from a subset-count parity

The formal-group experiment led to a public binomial coefficient whose residue splits a balanced semiprime. Sorting the subsets behind it by their sum reveals the larger prime in a single residue. Passing to a related subset count with one copy of each label makes a different simplification possible. For every odd semiprime with distinct prime factors, the smaller factor can be read from a logarithmic number of *ordinary parity bits*, each specified by two public binary integers. Computing one such bit quickly is still open here. The identities below are elementary and independent of RH. [Earlier modular-binomial reduction](lean-followup/formal-frobenius.md)

## The first even count occurs at the smaller prime

Let $V_N(k)$ count the $k$-element subsets of $\{1,\ldots,N-1\}$ whose sum is $1\bmod N$. This is the number of weight-$k$ words in the syndrome-one binary Varshamov–Tenengolts deletion-correcting code. Write $W_N(y)=\sum_k V_N(k)y^k$. Bibak and Milenkovic give the weight enumerator and individual coefficients in Theorems IV.7 and IV.8. In our notation, their integer identity for odd $N$ reads

$$
N(1+y)W_N(y)=\sum_{d\mid N}\mu(d)(1+y^d)^{N/d}.
$$

Indeed, adjoining the unused label zero multiplies the enumerator by $1+y$. Evaluating the subset product for all $N$ labels at a character of order $d$ then gives $(1+y^d)^{N/d}$. Summing the character weights for the target residue $1$ gives the Ramanujan sum $\mu(d)$. This identifies exactly which literature formula the reduction uses. [Bibak and Milenkovic, §IV.D](https://arxiv.org/pdf/1812.09627#page=6) · [Li and Wan on subset sums in finite abelian groups](https://www.math.uci.edu/~dwan/liwan4.pdf)

**Threshold.** Suppose $N=pq$ for odd primes $p<q$. For odd $1\le k<q$ there is an exact parity formula

$$
V_N(k)\equiv \binom{q-1}{\lfloor k/p\rfloor}\pmod 2.
$$

To see it, work in $\mathbb F_2[[y]]$. In degrees below $q$ the terms indexed by $q$ and $N$ are both constant and cancel. Consequently

$$
W_N(y)\equiv(1+y)^{N-1}
+(1+y+\cdots+y^{p-1})(1+y^p)^{q-1}\pmod {y^q}.
$$

The first term has only even powers since $N-1$ is even. The second supplies one coefficient of $(1+y^p)^{q-1}$ per block of $p$ consecutive degrees. In particular,

$$
V_N(k)\bmod 2 =
\begin{cases}1 & k<p,\\0 & p\le k<\min(2p,q),\end{cases}
\qquad (k\text{ odd}).
$$

Both inputs $N,k$ and the modulus $2$ are public. This is the parity of the actual integer count itself. Taking the parity of the original ordinary binomial coefficient would instead be an easy Lucas digit test and would give a different answer.

**Decoding.** Let $B$ be the largest odd integer at most $\lfloor\sqrt{N}\rfloor$. Then $p\le B<q$. Probe odd weights $1,3,7,15,\ldots$, capping the last probe at $B$. If the previous probe $k$ is below $p$, its successor is at most $2k+1<2p$. Thus the first probe that crosses $p$ gives zero. Binary search among the odd weights in the bracket recovers $p$ in $O(\log N)$ oracle calls, including for unbalanced inputs where the bit can change again at higher weights. For $N=13231$, direct counting gives parity $1$ at $95,97,99$ and parity $0$ at $101,103,105$, recovering $101$ and hence $131$.

**Cost.** The published formula sums over divisors of $N$. With $p,q$ known, a binary digit test evaluates the displayed binomial parity. In the other direction, an evaluator with cost $T(\log N)$ factors every promised input in $O(\log N)$ calls of that cost plus polynomial overhead. On the threshold interval the parity also equals the indicator of $\gcd(k!,N)=1$. Block factorial techniques therefore give a reference point of roughly $\sqrt{k}$ operations up to logarithmic factors, or $N^{1/4}$ for $k$ near $\sqrt N$. This is an upper bound for that approach. A general factoring algorithm can of course evaluate the bit by first finding $p,q$. [Costa and Harvey on block factorials and deterministic factoring](https://arxiv.org/abs/1201.2116)

## Where doubling loses the factor

The same threshold can be read from the parity of a bounded integer multiplication count. An identity submatrix explains why a direct low/high bit split of the modular multiplication constraint remains expensive over the binary field. [Divisor counting and the characteristic-two rank bound](parity-multiplication-cut.md)

Adjoin the zero label and write $G_j(z)$ for the size-$j$ row of $\prod_{i=0}^{N-1}(1+yz^i)$ in $\mathbb F_2[z]/(z^N-1)$. Write $J=1+z+\cdots+z^{N-1}$ and $J_p=\sum_{i=0}^{q-1}z^{pi}$. For $0<j<p$ there is a particularly easy public evaluator,

$$
G_j(z)=\big(\tbinom Nj\bmod2\big)J .
$$

In fact it works for every $\gcd(j,N)=1$. Translating every label by $h$ changes the sum by $jh$, so every sum occurs equally often. Since $N$ is odd, the parity in each bin equals the parity of the total, computable by a binary digit test.

At $j=p$, the first exceptional row is

$$
G_p(z)=J_p+\big(1+\tbinom Np\big)J\quad\text{in characteristic two}.
$$

Indeed the row takes value $\binom Np$ at the trivial character, $q\bmod2=1$ at a character of order $p$, and zero at the other orders. These are exactly the character values of the right side. Thus the public rows below $p$, even together with $G_0=1$, belong to the two-dimensional algebra spanned by $1,J$. Since $J^2=J$, arbitrarily many additions, cyclic convolutions and squarings of those rows stay in that algebra. $G_p$ is outside it. This rules out producing the first exceptional row by exponentiating or combining only the completed lower rows. Algorithms retaining information from partial products can leave the algebra.

The distinction also explains the computational opening. *Any one full row* is easy to query on the semiprime promise. Compute $\gcd(j,N)$, apply the translation formula in the unit case, and use the divisor formula if the gcd yields a factor. The endpoint rows $j=0,N$ are singletons. Removing the zero label divides the polynomial by $1+y$, so $V_N(k)\bmod2$ is the prefix XOR of the full-row bits at residue one for $j=0,\ldots,k$. The factor is encoded in this prefix, while an individual nontrivial gcd hit already reveals its factor. We found no way to evaluate the prefix from its endpoints. Block algorithms for scalar $q$-products provide a comparison, but also require specifying where the cyclic product is evaluated. [Kosters on fixed-cardinality subset sums](https://www.sciencedirect.com/science/article/pii/S0097316512001689) · [Bostan and Yurkevich on fast $q$-products](https://arxiv.org/abs/2012.08656)

## Two limitations on coefficient extraction

**An explicit small Fourier field usually sees only the trivial root.** Distinguish the variable recording a subset's sum from $y$, which records its size. Evaluation in the sum variable at a nontrivial $N$-th root over $\mathbb F_2$ requires an extension of degree at least

$$
D_N=\min(\operatorname{ord}_p(2),\operatorname{ord}_q(2)).
$$

This bound is attained by a root of prime order. A matrix $Z$ over $\mathbb F_2$ satisfying $Z^N=I$ in dimension less than $D_N$ also gives only $Z=I$. Its eigenvalues lie in extensions of degree at most its dimension, and $X^N-1$ has simple roots since $N$ is odd.

For distinct primes drawn uniformly from $[X,2X]$, the fraction of pairs with $D_N\le D$ is $O(D^2/X)$. Every exceptional prime divides $\prod_{j=1}^D(2^j-1)$, whose logarithm is $O(D^2)$. There are at most $O(D^2/\log X)$ exceptional primes in the interval, and the prime number theorem gives $\Theta(X/\log X)$ primes there. In particular, with probability tending to one the first nontrivial degree exceeds $\lfloor\sqrt X/\log X\rfloor$, of order $N^{1/4}/\log N$. This concerns explicit root representations. An aggregate of many conjugates could still admit a short computation.

**A uniform fixed finite-state rule for the binary digits is impossible on all odd inputs.** In fact for every odd composite $n$, the first odd $k$ with $V_n(k)$ even is its least prime factor $s$. For prime $n$, all odd $k<n$ have odd count. To prove the composite case, reduce the divisor formula modulo $2$ and discard degrees above $s$. Only squarefree divisors contribute. The nontrivial squarefree divisors are odd in number and contribute $1+y^s$ in total, since the coefficient of $y^s$ from $d=s$ is the odd integer $n/s$. Dividing by $1+y$ leaves $(1+y)^{n-1}$ plus $(1+y^s)/(1+y)$ through degree $s$. For a prime the same two terms with $s=n$ give the complete enumerator.

If a single finite automaton computed the parity from synchronized, padded binary digits of $n,k$, one could guess $k$, check the regular conditions that $k$ is odd and $1\le k<n$, and recognize an odd composite by an even answer. Closure under projection and complement would make the canonical binary language of odd primes regular. To see the contradiction, take a sufficiently long accepted prime word of value $r$ and pump a nonempty loop word $v$ in its accepting path. Appending $v$ acts on prefix values modulo $r$ by the permutation $u\mapsto 2^{|v|}u+\operatorname{value}(v)$. A positive number of extra loops returns the prefix to the same residue. The resulting longer accepted word represents a larger multiple of $r$.

This also excludes a fixed rational series over $\mathbb F_2$ with invertible constant denominator whose bivariate coefficient table supplies the bits on those inputs. For such a series $P/Q$, binary sections have the form $\Lambda_{i,j}(PQ)/Q$ by $Q(x,y)^2=Q(x^2,y^2)$. Here $\Lambda_{i,j}$ keeps monomials with exponent parities $(i,j)$ and halves the adjusted exponents. The numerator degrees in each variable stay bounded by the initial maximum of the degrees of $P,Q$, giving only finitely many states. The argument leaves room for algorithms with memory growing with $\log N$ and for representations valid only on semiprimes. [Rowland and Yassawi on finite automata and rational diagonals](https://arxiv.org/abs/1310.8635)

## How the original binomial singles out one residue class

For odd primes $p<q$, let $N=pq$, $a=1+tN$ and $t\ge 0$. Take $a$ labelled copies of each residue modulo $N$. Let $A_t(b)$ count size-$N$ subsets summing to $b\bmod N$. Their total is the earlier binomial $\binom{aN}N$. If $q<2p$, their distribution simplifies to

$$
A_t(b)\equiv {\bf1}_{b=0}+tq\,{\bf1}_{p\mid b}\pmod N.
$$

In particular, the canonical residue of $A_1(0)$ is exactly $q+1$. The parity test above changes the family to single copies and variable weight. It does not require the residue of $A_1(0)$.

For a derivation, write $P(z)=\sum_{b=0}^{N-1}A_t(b)z^b$ and work modulo $z^N-1$. At an $N$-th root of order $d$, the value of $P$ is $b_d=\binom{aN/d}{N/d}$, by taking the coefficient of $y^N$ in $(1+y^d)^{aN/d}$. Put $S_h(z)=\sum_{j=0}^{N/h-1}z^{hj}$. Matching the four root orders over the rationals gives

$$
P=a+uS_p+vS_q+wS_1,\qquad
u=(b_p-a)/q,\quad v=(b_q-a)/p,\quad w=(b_1-b_p-b_q+a)/N .
$$

For odd prime $\ell$, the block congruence $\binom{\ell m}{\ell j}\equiv\binom m j\bmod\ell^2$ follows by expanding $(1+x)^\ell=(1+x^\ell)+\ell H(x)$ and observing that $H$ has degrees $1$ through $\ell-1$. Thus $q\mid u$, $p\mid v$, and $w$ is an integer multiple of $N$ by applying the congruence to the numerator at both primes. Also $b_q=\binom{ap}{p}\equiv1\bmod q$ since $ap\equiv p\bmod q$ and $p!$ is a unit there. Hence $v$ is a multiple of $N$. It follows even for unbalanced pairs that $P\equiv 1+uS_p\bmod N$. For $q<2p$, the earlier binomial reduction gives $b_1\equiv1+tq^2\bmod p$ and the block congruence gives $b_p\equiv b_1\bmod p$. This yields $u\equiv tq\bmod p$, and $q\mid u$ gives $u\equiv tq\bmod N$. Cyclotomic grouping and root-order evaluation are classical. [Kuszmaul on cyclic remainders and subset sums](https://arxiv.org/abs/1402.3839)

## Direct checks

Run the [check program](check_binomial_code_parity.py) with Python and NumPy. For each new label $j$, the parity calculation rotates the length-$N$ bit vector for size $k-1$ by $j$ and XORs it into the vector for size $k$, descending in $k$. It uses only $N$ and the maximum size. Computing the rows through size $K$ this way takes $O(NK)$ operations on $N$-bit vectors and $O(NK)$ bits of storage. The decoder receives only the parity of residue one.

The program checks 401 repeated-residue counts by direct integer dynamic programming modulo $N$. It splits 95 distinct-prime semiprimes with 430 queries to directly computed parity rows, compares all 1,048 sampled odd weights to the formula, and checks the first even count on every odd integer from 3 to 121. It also verifies the first nontrivial extension degree on four examples. The outstanding computational question is whether a single requested parity can be evaluated from binary $N,k$ while avoiding both the enumeration of cyclic residues and the divisor sum.
