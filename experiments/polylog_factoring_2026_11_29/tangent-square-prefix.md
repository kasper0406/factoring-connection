# Exact modular-square prefixes by rational tangents

Let $n\ge3$ be odd and $b=\lceil\log_2(n+1)\rceil$. The preceding factoring reduction needs the parity of the number of $1\le x\le(n-1)/2$ for which $1\le[x^2]_n\le L$. The evaluator here computes the exact integer count from $n,L$ in $O(n^{2/3}\operatorname{poly}(b))$ bit operations and polynomial working space. Composing it with the existing Las Vegas reduction gives complete factoring in that same expected bound up to polynomial factors in $b$. Harvey and Hittmeir's established deterministic general factoring bound is substantially faster. The point of this evaluator is that its geometry also gives a matching exponent lower bound for covering this particular cap by rational strips of bounded thickness. [Monic reduction](../polylog_factoring_2026_11_28/half-square-prefix.md) · [Harvey and Hittmeir](https://doi.org/10.1090/mcom/3708)

## A chart with four boundary lines

For any canonical coefficient $1\le c<n$, write $F_h(x)=\lfloor(cx^2-h)/n\rfloor$. The difference $F_1(x)-F_{L+1}(x)$ is exactly the indicator of the positive output window, including when $n$ has a square divisor. We sum it over an arbitrary input interval of $H$ consecutive integers in $[0,n)$. A zero coefficient or empty output window gives count zero.

At a block start $s$, take a reduced convergent $a/q$ of $2cs/n$. Choose the largest integer $T\ge0$ certified by

$$|2csq-an|T+cqT^2\le 2n.$$

Among convergents with $cq^3\le n$, use the one giving the longest such block and clip it to the remaining input. Every untruncated span is at least $B=\lfloor(n/c)^{1/3}\rfloor$. Indeed, for the last convergent of denominator at most $B$, either the slope is exact or the error is less than $1/(qB)$ by the next-convergent bound. Thus each term of the certificate is at most $n$ for $T=B$. Euclid lists the convergents and an integer square root gives the certified span for each. Near a rational slope of small denominator a block can be substantially longer.

Set $t=x-s$, $K=\lfloor q(cs^2-h)/n\rfloor$, and

$$g(t)=q(c(s+t)^2-h)/n-at.$$

On $0\le t\le T$ we have $K-2\le g(t)< K+3$. Replacing $g$ by $K$ gives the baseline sum $\sum_{t=0}^T\lfloor(at+K)/q\rfloor$, computed by the repository's Euclidean linear floor sum. A point on level $j=qy-at$ is present exactly when $j\le g(t)$. Only four integer levels can differ from baseline membership, namely $K-1,K,K+1,K+2$. On a level $j$, possible $t$ form the class $at\equiv-j\pmod q$. The missed points are exactly those satisfying

$$cq t^2+(2csq-an)t+q(cs^2-h)-nj+1\le0.$$

An integer square root of the discriminant gives the inclusive interval in $t$. Count its intersection with the input interval and congruence class by division. This handles negative baselines, tangent equality, and $q=1$. All quantities, including running sums, have $O(b)$ bits. There are $O(1+H(c/n)^{1/3})$ blocks, each using polynomially many bit operations and polynomial space. At $c=1$, $H=(n-1)/2$ this gives the claimed bound. The check also uses the existing primality, perfect-power and bisection routines for complete factoring. The bit-cost theorem permits AKS for primality. [Evaluator](tangent_square_prefix.py) · [Euclidean floor sum](../../src/analytic/ladder.py) · [Previous reduction code](../polylog_factoring_2026_11_28/half_square_prefix.py)

## Why adaptive choice of tangents stops at this exponent

Consider any cover of the integer half-inputs by real intervals in $[0,n/2]$. On each interval require integers $a,q$ with $q\ge1$ such that the oscillation of $q x^2/n-ax$ is at most $C$, with $C\ge1$ fixed or polynomial in $b$. Different intervals may choose different tangents, locations and lengths, even with knowledge of the factors. Each long interval has few eligible slopes.

For an interval of length $t\ge T$, comparing the two endpoints with their midpoint gives $qt^2/(2n)\le2C$. Its average derivative has magnitude at most $C/t$, and each endpoint derivative differs from the average by $qt/n$. Consequently every $x$ in it satisfies

$$q\le 4 Cn/T^2,\qquad |2qx/n-a|\le 5C/T.$$

For $T\gg C$ there are $O(q)$ possible numerators per denominator since $0\le2x/n\le1$. For each such fraction the allowed set contains at most $1+5Cn/(qT)$ integer inputs. With $D=4Cn/T^2$, summing to $D$ bounds the entire union of the long intervals by $O(D^2+CnD/T)$. Take $T=A(C^2n)^{1/3}$ for a sufficiently large absolute $A$. The second term is $O(n/A^3)$ and the first is $o(n)$ for $C\ge1$. A positive fraction of the half-inputs must then be covered by intervals shorter than $T$, each containing at most $T+1$ integers. The cover needs $\Omega(n^{2/3}/C^{2/3})$ intervals. The implemented charts have $C\le4$. This is a limit on explicit bounded-oscillation covers. It leaves open an identity that computes a sum over many intervals at once.

There is also an arithmetic restriction on using just a few local readings. Take $n=pq$ with distinct balanced odd primes and a unit multiplier that is a nonresidue only at $p$. The normalized bit changes at every $q,2q,\ldots,(p-1)q$. A local count using any unit scaling can change at one of these cutoffs only if its input window contains an $x$ divisible by $q$. Each such $x$ contributes to at most one of the jumps for that reading. Thus a fixed Boolean function of window counts, at the same cutoff $L$, needs $\sum_i(1+H_i/q)\ge p-1$ to reproduce the whole profile, where $H_i$ are its window lengths. This also applies when the Boolean function is given the counts as integers. The bound concerns a single fixed combiner over all cutoffs. It allows algorithms to address selected rational cutoffs differently.

## Existing work and verification

Vallée already uses rational approximations to $2x/n$ and counts points on lines near a modular parabola. The project's earlier Farey floor-sum algorithm treats general convex rational polynomials by cutting each chart into monotone runs. Its report identifies the scale $H\beta^{1/3}$ for curvature $2\beta$. The present contribution is the certified four-line specialization at arbitrary square cutoffs, the uniform bit bound and the converse for every adaptive cover of the stated type. Huang and Li's bounds for lattice points under the dilated parabola estimate the discrepancy, which can be of square-root order. They do not give unit-resolution evaluation at these cutoffs. [Vallée, §§3–4](https://doi.org/10.1090/S0025-5718-1991-1068808-2) · [Repository Farey implementation](../../src/floorsum/farey.py) · [Earlier assessment](../../notes/floorsum_results.md) · [Huang and Li, Theorem 1](https://huixil.wordpress.com/wp-content/uploads/2020/06/on_two_lattice_points_problems_about_the_parabola.pdf)

Exact comparisons cover every canonical coefficient and cutoff on odd moduli from 3 to 65, plus 800 seeded arbitrary windows, for 48,704 comparisons. Four end-to-end factorizations include repeated primes, four distinct primes, and $1{,}022{,}117=1009\cdot1013$. At the 1024-bit modulus $n=6\cdot2^{1021}+1$, one chart near slope $1/3$ counted 32 windows in output space on an input interval of length $\lfloor\sqrt n/4\rfloor$. An independent calculation split the input indices modulo three and counted crossings of an increasing quadratic. This large test exercises one local interval. The full half-input took 126, 586, 2,714, 12,655 and 58,684 charts at $n=10007,100003,1000003,10000019,100000007$ respectively.

Run the following from the repository root with its Python dependencies, including SymPy, gmpy2 and python-flint.

```sh
PYTHONPATH=. python experiments/polylog_factoring_2026_11_29/check_tangent_square_prefix.py
```

A separate calculation uses an alternating square-root identity to expose precisely the first derivative that retains the missing parity. It also bounds the predictive value of a single local square-root count. [Global cancellation and the one-wrap bound](winding-square-prefix.md)
