# Adaptive residue choices and early square dependencies

**12 December 2026 · Track A · Proposed unconditional bound.** The argument below permits a different list of rows on each long arithmetic progression of inputs, even when successive residue queries choose their moduli from previous answers. Neither the recent preprints nor a heuristic about independent smoothness enters. The proof has been checked against the baseline note and finite tests. No priority claim or external proof review is implied.

## Statement

Write $L=\sqrt{\log X\log\log X}$ and $\mathcal L=e^L$. Fix $0<\delta\le1$, $c>0$ and $C>0$. Partition the integers $X\le N<2X$ into disjoint finite arithmetic progressions of lengths $H\ge X^{\delta-o(1)}$, with the little-oh uniform. If truncated end pieces are omitted, add their total length to the exceptional count.

On each progression choose at most $T=\lfloor\mathcal L^c\rfloor$ rows

$$R_i(N)=A_i-k_iN,\qquad |A_i|,k_i\le X^C,\quad k_i\ge1,$$

with distinct ratios $A_i/k_i$. All choices are integral and fixed on the progression. After seeing $N$ one may select any subset of the list. The total number of inputs for which there is a zero row or **some row has no prime of odd valuation absent from all other rows** is at most

$$X\mathcal L^{c-\delta/(2c)+o(1)}.$$

Thus for $c<\sqrt{\delta/2}$ every nonempty subset has nonsquare absolute product, outside a set of size $o(X/\log^2 X)$. This also excludes dependencies on almost all inputs in any cohort of size $\gg X/\log^2 X$. The result bounds what the available list can contain. It makes no claim about the time to query a much larger list or the difficulty of factoring by other means.

## What changes under adaptive residue queries?

Start with $b=\lfloor\sqrt N\rfloor$. In each bucket allow a finite deterministic decision tree asking for $N\bmod q_j$, with $q_j$ determined by the previous answers and $b$. Each nonempty transcript is exactly the intersection of the bucket and a single residue class modulo the path's least common multiple $Q$. This follows by induction from the generalized Chinese remainder theorem. The same applies with random coins fixed independently of the input.

If $Q\le X^{\theta+o(1)}$ on every path, $0\le\theta<1/2$, full buckets give $\delta=1/2-\theta$. The two partial buckets at the dyadic endpoints cost $O(\sqrt X)$ inputs. Consequently the new threshold is

$$c<\tfrac12\sqrt{1-2\theta}.$$

For example, reading the lowest quarter of all input bits in addition to $b$ permits about $X^{1/4}$ possible lists per bucket. The bound still excludes square dependencies for $c<1/\sqrt8$. A union bound over that many arbitrary lists loses the whole saving. Even $Q=X^{o(1)}$ can be larger than every fixed power of $\mathcal L$ while retaining the original $c<1/2$ threshold.

This is a restriction on the structure of the information, not a general bit-query theorem. In particular it applies if one reads low bits and supplies square numerators selected to force common factors at those bits. It does not cover arbitrary bits of an arbitrary function of $N$. Lists fixed at intermediate nodes can be pooled on a leaf provided the total number of distinct rows on the path is bounded by $T$.

## Proof

Fix a progression $N=N_0+qt$, $0\le t<H$, and one row. Remove its content on this progression by setting

$$g=\gcd(A_i-k_iN_0,k_iq),\qquad R_i=g(B-ht),\qquad \gcd(B,h)=1,\quad h>0.$$

Both $g,h$ are polynomially bounded since $q\le X$ for a progression with at least two members. Let $S$ contain exactly the primes dividing the nonzero integer

$$g\prod_{j\ne i}|A_i k_j-A_j k_i|.$$

There are $O_C(T\log X)$ such primes. Any prime outside $S$ dividing $B-ht$ to odd order divides the original row to that same order. It cannot divide another row by the determinant identity. Hence on a failing nonzero row

$$B-ht=\sigma d a^2,\qquad \sigma\in\{-1,1\},\quad d\text{ squarefree supported on }S,\quad a>0.$$

Content stripping matters. The residue choices could have forced all rows to share the same large prime power. Its primes are already allowed in $S$.

### Split by the squarefree kernel

Take $Y=\exp(\log X/\sqrt{\log\log X})$, so $Y=X^{o(1)}$ and $\log Y/L\to\infty$. A zero costs one input. If $d$ contains a prime $p>Y$, then $p\in S$. The condition $p\mid B-ht$ is impossible for $p\mid h$ and otherwise holds for at most $H/p+1$ inputs. This case costs $O_C(T\log X\,(H/Y+1))$, smaller than $H\mathcal L^{-K}$ for every fixed $K$ when $X$ is large.

**Small kernel $d\le H/Y$.** Drop the support constraint. Necessarily $\gcd(d,h)=1$, so $a^2\equiv\sigma Bd^{-1}\pmod h$ is a unit square-root equation. It has at most $2^{\omega(h)+1}$ roots, including the factor of four allowed at powers of two. For $h=1$ the single residue suffices. For each sign the possible $a$ lie in an interval of length at most $\sqrt{hH/d}$, because consecutive row values differ by $h$ and $\sqrt{x+y}-\sqrt x\le\sqrt y$ for $x,y\ge0$. Each $a$ determines $t$. Summing over $d$ and the two signs gives

$$O\!\left(2^{\omega(h)}\left(H/Y+H/\sqrt{hY}\right)\right).$$

This too is smaller than $H\mathcal L^{-K}$ for every fixed $K$. Indeed, $h\ge\omega(h)!$ gives $\omega(h)=O_C(\log X/\log\log X)$, so $2^{\omega(h)}=Y^{o(1)}$. This step avoids counting large prime squares individually, which would spoil the bound on short progressions with large step.

**Large kernel $d>H/Y$ with all its primes at most $Y$.** Multiply those primes until the product $D$ first exceeds $H/Y$. Then $H/Y<D\le H$ and $D\mid B-ht$. Each such $D$ costs at most $2H/D$ inputs by primitivity. Putting $\alpha=(\log\log X)/(2cL)$, the sum is at most

$$2H(H/Y)^{-\alpha}\prod_{p\in S}(1+p^{\alpha-1}).$$

For the product, replace $S$ by the same number of smallest primes, all at most $z=T(\log X)^{O_C(1)}$ by Chebyshev's bounds. The log of the product is at most $\sum_{p\le z}p^{\alpha-1}$. On intervals $e^j<p\le e^{j+1}$ Chebyshev gives a bound $O(e^{\alpha j}/j)$ for $j\ge1$. Split at $1/\alpha$ and sum a geometric series above it, using $1/j\le\alpha$. The total is

$$O(1+\log(1/\alpha)+e^{\alpha\log z})=O(\sqrt{\log X})=o(L).$$

Meanwhile $\alpha\log(H/Y)\ge (\delta/(2c)-o(1))L$. Thus each row contributes at most $H\mathcal L^{-\delta/(2c)+o(1)}$ exceptions. Sum over the at most $T$ rows, then sum the **actual progression lengths**. They total $X+O(1)$, regardless of transcript count. This proves the claim.

## Audit and relation to prior work

- **Baseline pages 2–3.** I found no fatal issue. The large-square count there uses interval length $k_i\sqrt X$ and row size $X^{1+o(1)}$, so it should not be carried over verbatim when the progression step is large. The proof above replaces that step. Its conclusion permits any odd exponent, while the baseline proves exponent exactly one. Both exclude square products. The separate fixed-weight argument on page 3 uses positive offsets to avoid zero rows and fixed weight for the divisor bound. The ideal norm count there is valid in the maximal quadratic order even when $d_1d_2$ is not squarefree, since different squarefree $d_1,d_2$ have nonsquare product.
- [smoothbuild, Lemma KI](https://github.com/kasper0406/factoring-connection/blob/026856012f35175b6a5730ac8e74b467272e25d3/notes/smoothbuild_results.md#L186-L197) supplies the matrix interpretation. The counting above certifies a distinct singleton for each row in the stated input model.
- [sihard, section 5](https://github.com/kasper0406/factoring-connection/blob/026856012f35175b6a5730ac8e74b467272e25d3/notes/sihard_results.md#L389-L457) discusses the cost of a union over possible transcripts in a related smooth-number construction problem. Here the progression structure is what avoids paying that cost. [detqs](https://github.com/kasper0406/factoring-connection/blob/026856012f35175b6a5730ac8e74b467272e25d3/notes/detqs_results.md#L175-L185) uses residue stratification for a different question about relation supply.
- [The priced valuation model](https://github.com/kasper0406/factoring-connection/blob/026856012f35175b6a5730ac8e74b467272e25d3/notes/lowerbound_results.md#L25-L53) allows broader forms of adaptation with conditional smoothness and quota hypotheses. This argument does not remove those hypotheses in that model.

## Reproduction and limits

Run `python3 check_progressions.py` in this directory with Python 3.10+ and assertions enabled. [Recorded output](checks.txt) covers 10,800 inputs across 1,260 residue leaves, with 4,764 row-and-leaf contents greater than one. The script exhausts all 31 nonempty subsets of each five-row list and checks the witness implication, unit-root bound, truncation and parity. It found 1,325 subsets with square absolute product. No participating row had a certificate. A cutoff of three exercises the branches at small sizes. These checks do not estimate the asymptotic threshold.

For example, with $C=3$, a terminal cell of size one can choose $A=(N+1)^2,k=4$ and obtain $(N-1)^2$ immediately. This trivial dependency shows why unrestricted input-dependent coefficients break the conclusion even when numerators are squares.

**Next test.** Replace low-bit queries by masks of dispersed input bits. For each cell, bound the counts in residue classes of moduli $D$ supported on the determinant primes, plus the small-kernel square counts. For a first falsification attempt, take every other low bit as the mask. A pointwise $O(H/D)$ estimate for all $D\le H$ already fails for powers of two when many low bits are fixed. Any viable generalization must charge that concentration or exploit an average across moduli.

