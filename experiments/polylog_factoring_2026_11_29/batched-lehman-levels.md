# Testing many weighted factor sums in one batch

For a product of two distinct primes, the [batch evaluator](batched_lehman_levels.py) returns **every** positive integer $S$ in a specified interval for which $S^2-24N$ is a square. A window of $K$ consecutive levels costs $\widetilde O(1+\sqrt K)$ expected bit operations up to factors polynomial in the input bit length. The answer is exact on every terminating run. It also accepts the signed, strided level ranges from the [coupled divisor interval search](coupled-divisor-blocks.md). Sharing one baby-step table across these ranges recovers the $N^{1/5+o(1)}$ scale on a full balanced divisor search.

Harvey's Algorithm 4.1 supplies the product-tree collision test. Harvey and Hittmeir already share baby steps across slopes and use a squared modulus as the level stride. The repository's [earlier audit](../../notes/cycloharvey_results.md) describes these exponent balances. This experiment derives the map for our actual interval solver, handles collisions for small-order bases, implements the exact square-interval predicate, and measures the construction as well as the search. The reported exponents are classical benchmarks. [Harvey, §§2–4](https://arxiv.org/pdf/2010.05450) · [Harvey and Hittmeir, Algorithms 4.1 and 4.3](https://arxiv.org/pdf/2105.11105) · [Harvey and Hittmeir on deterministic order construction](https://arxiv.org/abs/2601.11131)

## A window of squares and a window of weighted sums

If $S^2-y^2=24N$, the positive integers $(S-y)/2,(S+y)/2$ multiply to $6N$ and have sum $S$. Assume initially $N=pq$ with distinct $p,q>3$. When both primes are on the same side, all possible sums are the four public values $c+6N/c$ for $c\mid6$. When the primes are separated, the weights are $(1,6)$ or $(2,3)$ in either prime orientation. Thus **two weighted runs plus the four public checks** cover the literal square question. Searching only $3p+2q$ could miss a square. A recovered factor permits exact enumeration of all sums of factor pairs and filtering to the requested interval, including when a collision gives a factor incidental to that interval. Inputs divisible by 2 or 3 are handled directly.

For the existing dyadic search, retain its notation $d=d_0+mx$, $e=e_0+ma x+m^2z$ and $t=Qz-Px$. Put $A=-aQ-mP$ and $B=Q$. Then at an exact factor pair
$$
A d+B e=A d_0+B e_0+m^2t .
$$
Each node consequently supplies public integer weights, a start value, a level count and the stride $m^2$. Signs of the weights do not affect the reduction.

## Collision test and base setup

Write a run as $S=S_0+h k$, $0\le k<K$, with weights $(A,B)$. For a genuine level $S=A p+B q$, Fermat gives $S\equiv A+B N\pmod{p-1}$. This holds at the prime attached to $A$ in either orientation. For a unit $g$, put $r=g^h\bmod N$. With block size $b$, the baby list is $r^i$ for $0\le i<b$. Giant $j$ is
$$
g^{A+B N-S_0}r^{-bj}\pmod N .
$$
Every hit $k=bj+i$ gives equality modulo at least one prime. All runs with the same stride share their babies.

**Certifying the babies.** Sample $g$ uniformly from $1,\ldots,N-1$. A nonunit immediately splits this semiprime. For a unit, compute $\gcd(r^i-1,N)$ for $1\le i<b$. A proper gcd splits $N$. If all gcds are one, the babies are distinct at **both** primes. If a gcd equals $N$, we have a public multiple $E=hi$ of the order of this particular $g$. Strip the powers of two from $E$, raise $g$ to its odd part, then square successively, testing gcds with the value minus one. Retry with a fresh base only if this also fails.

For a uniform unit, the two local orders have unequal 2-adic valuations with probability at least $1/2$. Indeed the two cyclic-group components are independent, and every atom of the valuation distribution in an even-order cyclic group has mass at most $1/2$. When the valuations differ, a known order multiple always exposes a proper factor in the squaring chain. Thus each trial either splits, certifies the babies, or retries, with at most two trials in expectation. This argument works for any positive public stride, even when no base has the requested order. It uses the classical order-to-factor argument and requires neither the prime factors nor a supplied high-order element. [Shor, §5](https://arxiv.org/abs/quant-ph/9508027)

**Handling exact and partial collisions.** Sort the babies with their indices. For a giant equal to a baby modulo $N$, test the one indexed level (when inside the run) by solving $A d^2-Sd+BN=0$ over the integers. Removing that giant then loses no genuine level since the babies are already distinct modulo both primes. For remaining distinct giants $v_j$, construct $F(X)=\prod_j(X-v_j)\bmod N$ by a product tree. Evaluate it at every baby by one geometric-progression convolution. For $T(i)=i(i-1)/2$, the identity $ij=T(i+j)-T(i)-T(j)$ gives the convolution over the composite ring using only powers and inverses of the unit $r$. A proper gcd of an evaluation splits $N$. If an evaluation is zero modulo $N$, scanning the giants for that one baby must produce a proper gcd because all full-modulus matches have been removed. If all tests miss, none of the requested weighted levels is a genuine split sum.

**Cost.** With $R$ nonempty runs, common stride and $W=\sum K_i$, use $b=\min(\max K_i,\lceil\sqrt W\rceil)$. There are at most $R+W/b$ giants. Including base certification, sort-and-match, polynomial construction, convolution, gcds and the possible final scan, expected work is $\widetilde O(R+\sqrt W)$ up to polynomial factors in the bit lengths of $N$, weights, stride and endpoints. Reading empty runs and building the input windows are additional costs. The implementation uses python-flint for polynomial multiplication. The asymptotic bound uses fast polynomial arithmetic. For one run, up to unit factors the collision product is also a finite $q$-Pochhammer product. A square-root cost for evaluating such products over a field is known. [Bostan and Yurkevich, Theorem 1](https://arxiv.org/abs/2012.08656)

## Cost over divisor intervals and comparison with known methods

Consider an interval of $H$ integers in $[D,2D]$ with $D\asymp\sqrt N$. Keep the odd candidates and use $m=2$, so every piece has stride four. On a piece of width $w$, the secant argument in the previous note gives an integer range of width $O(w/J+Jw^2/D)$ by taking a continued-fraction denominator up to $J$, for $1\le J\lesssim w$. Taking $J$ of order $\min(w,\sqrt{D/w})$ gives $O(1+w^{3/2}/\sqrt D)$ levels per piece. Constructing a piece costs polynomially many bit operations in $\log N$. With $R=O(1+H/w)$ pieces, the batch costs $\widetilde O(R+\sqrt{R(1+w^{3/2}/\sqrt D)})$ with the same bit-length convention. Choose $w$ of order $\min(H,H^{2/5}D^{1/5})$ to obtain
$$
\widetilde O\big(1+H^{3/5}D^{-1/5}\big).
$$
A full balanced band has $H\asymp D$, giving $D^{2/5}=N^{1/5}$. This bypasses the previous lower bound for *individually listing* levels. Our bound does not improve Harvey's full-range exponent. For short intervals one should also compare with tiling by Coppersmith windows of size of order $N^{1/4}$ for balanced factors. [Coppersmith on factoring with high bits known](https://doi.org/10.1007/s001459900030)

There is a second baseline for the literal square-interval result. With fixed positive weights $A,B$, the two continuous preimages for $d$ are $(S\pm\sqrt{S^2-4ABN})/(2A)$. From $S\ge 2\sqrt{ABN}$ through a window of length $K$, the variation of each preimage is $O(K+N^{1/4}\sqrt K)$ by concavity of the square root of $S^2-4ABN$ on this domain. Thus for balanced factors and $K\lesssim\sqrt N$, covering both preimages by Coppersmith windows gives $O(1+\sqrt K)$ such calls. Both orientations of the weights are allowed so the larger factor can be covered as well. Far from the minimum, the preimages can be shorter still. The measured success of batching one particularly flat window does not give a new asymptotic factoring bound. For the explicit baby/giant lists, $b$ babies and $t$ giants can index at most $bt$ distinct offsets in one run. Improving the square-root exponent would require more than optimizing the lengths of those lists.

## Direct checks

Run the [checks](check_batched_lehman_levels.py) with Python 3 and python-flint, from this directory:
```sh
python check_batched_lehman_levels.py
```

The checker compares 637 literal square intervals to an integer-square-root scan, 390 divisor intervals to known factors, and 390 signed runs to their true weighted levels. It checks 390 translations of dyadic progressions, the convolution against direct polynomial evaluation, and separate paths for small-order retry, order-multiple recovery, full-modulus matches and mixed collisions. Random bases use a fixed seed in these checks for reproducibility. The evaluator defaults to fresh uniform draws.

On $N=1815587752780354099257751$ (81 bits), the planted primes are $1099511627803$ and $1651267441717$, chosen with ratio near $3/2$. With $S_0=\lceil\sqrt{24N}\rceil=6601068554919$, the first $2^{22}$ levels contained just $S=6601069766843$. The next disjoint $2^{22}$ levels had no hits. Each used 2,896 order checks, 2,897 baby values and 2,896 giants. A separate direct integer-square-root scan agreed on both intervals. The batch also searched the first $2^{30}$ levels, using 46,340 order checks, 46,341 babies, 46,342 giants and a degree-46,342 polynomial. The same single hit was verified from the complete factor-pair list for $6N$.

On a separate 61-bit semiprime, the public divisor band $[\lceil\sqrt{N/2}\rceil,\lfloor\sqrt N\rfloor]$ contained 370,483,872 candidate integers. Constructing 2,244 windows produced 699,162 levels. The shared batch found the smaller prime using 632 babies and 2,244 giants. The modulus here was $1000000007\cdot1599999983$. These counts describe algorithm operations and include the number of windows constructed. They are not bit-operation totals or a comparison with optimized general-purpose factoring software.

The [variable-modulus follow-up](variable-modulus-sum.md) aligns different prime-square strides and proves an $N^{1/6+o(1)}$ expected-work search that splits almost all balanced prime pairs in a specified distribution.
