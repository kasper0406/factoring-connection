# How small can the multiplier in McKee’s Euler construction be?

Choosing a first representation from the input works immediately. Write $N=a^2+d$, with a positive integer $a<\sqrt N$. A second representation $kN=x^2+dy^2$ with $x/y\not\equiv\pm a\pmod N$ yields a proper gcd for a product of distinct odd primes when the coordinates and $a$ are units. Can we choose $a$ so a small $k$ suffices?

McKee used this exact planting rule in 1996. After preliminary checks, reduction of binary quadratic forms guarantees a suitable multiplier through $\sqrt{4d/3}$. Taking $d$ of order $N^{2/3}$ gives his deterministic $O_\varepsilon(N^{1/3+\varepsilon})$ algorithm. This ordinary power of $N$ is asymptotically much larger than $L_N[1/3,c]$. Our earlier [fixed-coefficient study](forced-chord-cancellation.md) bounded the number of targets in windows around preselected locations. The question here concerns the existence of a second point anywhere, even when the first point and the coefficient can depend on the entire input. The literature search located McKee's guarantee and the weighted prime sums in Lehman–Harvey methods. We derive the following counting bound here and make no priority claim. [McKee, §§2–4](https://doi.org/10.1112/blms/28.4.351) · [Harvey, §§2–4](https://arxiv.org/abs/2010.05450) · [Earlier project work on weighted prime sums](../polylog_factoring_2026_11_29/batched-lehman-levels.md)

## A density bound uniform over the choice of coefficient

Fix $C>0$ and $1\le K\le X^C$. Among the integers $N\in[X,2X]$, at most
$$
                  K X^{5/6+o(1)}
$$
have **any** positive integers $a,d,x,y,k$ satisfying
$$
 N=a^2+d,\quad kN=x^2+dy^2,\quad d\le C X^{2/3},\quad k\le K,\quad y^2\ne k.
$$
The last condition removes scaled copies of the first representation. We count every other solution, including ones that might still give a trivial gcd. The bound holds even if every value of $a$ can be tried for free. For $K=X^{1/6-\delta}$, with fixed $0<\delta<1/6$, the exceptional set has size at most $X^{1-\delta+o(1)}$. Balanced semiprimes occupy $\gg X/(\log X)^2$ places in this interval by the prime number theorem, so their exceptional proportion also tends to zero. In particular $K=L_X[\alpha,c]$ for any fixed $0<\alpha<1$ gives at most $X^{5/6+o(1)}$ exceptional inputs. This counts the **values** of small multipliers that can work. An algorithm that selects a large useful multiplier directly could take much less time than enumerating all smaller ones.

**Proof.** Eliminating $N$ gives
$$
 x^2-k a^2=(k-y^2)d, \qquad x^2\equiv (ay)^2\pmod m,\quad m=|k-y^2|>0.
$$
For $D\le d<2D$ within the allowed range, $a\asymp\sqrt X$ and $y\le\sqrt{2KX/D}$. For fixed $a,k,y$, division by $x+\sqrt{k}a$ places $x$ in an interval within distance $O(Dm/\sqrt{kX})$ of $\sqrt{k}a$. That interval meets $O(1+D/\sqrt{kX})$ blocks of $m$ consecutive integers.

The number of square roots of $h^2\bmod m$ is at most $4^{\omega(m)}\gcd(h,m)$, including roots that are nonunits. At a prime power $\ell^e$, if $h^2\equiv0$ there are $\ell^{\lfloor e/2\rfloor}$ roots. Otherwise, writing $t=v_\ell(h)$, removing $\ell^{2t}$ leaves a unit square with at most four roots and $\ell^t$ choices of lift per root. Multiply these bounds by the Chinese remainder theorem. Here $m$ is polynomially bounded in $X$, so both $4^{\omega(m)}$ and the divisor count $\tau(m)$ are $X^{o(1)}$, uniformly. The same bounds apply to $m=1$ with a single residue class.

Since $\gcd(y,m)=\gcd(y,k)$ and $\sum_{a\le A}\gcd(a,m)\le A\tau(m)$, summing the count of candidate $x$'s over $a$ gives at most
$$
 X^{1/2+o(1)}\gcd(y,k)\left(1+\frac{D}{\sqrt{kX}}\right)
$$
for each $k,y$. Every such $x,a,k,y$ determines at most one $d$, hence at most one $N$. For each $y$, use
$$
 \sum_{k\le K}\gcd(y,k)\le K\tau(y),\qquad
 \sum_{k\le K}\frac{\gcd(y,k)}{\sqrt k}\le 2\sqrt K\,\tau(y).
$$
Both follow by expanding the gcd as a sum of Euler totients over common divisors. Summing over $y\le\sqrt{2KX/D}$ now bounds the number of targets in the shell by
$$
 X^{o(1)}\left(\frac{K^{3/2}X}{\sqrt D}+K\sqrt{XD}\right).
$$
For all $d\le K X^{1/3}$, simply count pairs $a,d$. This gives $O(K X^{5/6})$. For the remaining dyadic shells, the first term is at most $K X^{5/6}$, and $D\le C X^{2/3}$ gives the same bound for the second. The $O(\log X)$ shells are absorbed into $X^{o(1)}$.

An input-independent menu of large multipliers also has limited coverage. For a single prescribed $k$, sum the same candidate count over $y\le\sqrt{2kX/D}$ using $\sum_{y\le Y}\gcd(y,k)\le Y\tau(k)$. The bound on one shell is $X^{o(1)}(X\sqrt{k/D}+\sqrt{XD})$. At the McKee scale $d\asymp X^{2/3}$, this is $X^{5/6+o(1)}$ per multiplier for **every** $k=O(X^{1/3})$. An $X^{o(1)}$-entry list fixed for the size interval therefore covers at most $X^{5/6+o(1)}$ targets, even if it contains large or widely spaced multipliers. More generally, when $d\le C X^{2/3}$ and $k=O(\sqrt d)$, the first term in each shell is $O(X D^{-1/4})$. Count all smaller $d\le X^{2/5}$ by pairs $a,d$, then sum over the larger shells and the same subpower menu. This yields at most $X^{9/10+o(1)}$ targets. A selector that computes a large multiplier from the arithmetic of the individual input is outside these menu bounds.

**Two extensions.** With $d\le H\le X^{1-\epsilon}$ for fixed $\epsilon>0$, the same calculation gives $K(X^{5/6}+\sqrt{XH})X^{o(1)}$. Thus every subpower multiplier budget misses almost all targets even if the search extends to $X^{1-\epsilon}$.

The count also permits a planted point $k_0N=a^2+d b^2$ with $b,k_0\le X^{o(1)}$, uniformly over all those choices. Take $m=|k b^2-k_0y^2|$. If $m=0$ the slopes $x/y$ and $a/b$ agree. Otherwise $k_0x^2-ka^2=(k b^2-k_0y^2)d$ yields $(bx)^2\equiv(ay)^2\pmod{m'}$, with $m'=m/\gcd(k_0,m)$. As $d b^2=o(X)$, $a\asymp\sqrt{k_0X}$, and the interval for $x$ has length $O(Dm/\sqrt{kX})$. Replacing the period $m$ by $m'$ costs at most $k_0$; each residue of $bx\bmod m'$ has at most $b$ preimages for $x$. Finally $\gcd(y,m')\le\gcd(y,k b^2)\le b^2\gcd(y,k)$. All extra factors, the larger range of $a$, and the number of choices of $b,k_0$ are $X^{o(1)}$. The same counting proof and bounds follow, with productive meaning distinct slopes modulo global sign when the denominators are units.

## Coefficients comparable to N

There is a genuine difference when $d\asymp N$. For balanced odd primes $N=pq$ with $q/p<(1+\sqrt2)^2$, take $a=(q-p)/2$. Then $d=N-a^2>0$ and $x=(q+p)/2, y=1, k=2$ give a useful second point. Here the value of $a$ already determines the factors from $N$. The example pinpoints the selection problem.

For any useful point with unit coordinates and $a$ a unit,
$$
 (x-ay)(x+ay)=N(k-y^2).
$$
Exactly one of $p,q$ divides $x-ay$, and the other divides $x+ay$. After orienting the primes write $x-ay=pu, x+ay=qv$. Therefore
$$
              uv=k-y^2\ne0,\qquad 2ya=qv-pu.
$$
Conversely, checking these divisor pairs in both orientations, together with integrality, positivity, unit and primitivity tests, enumerates every admissible primitive split. If $d\ge cN$ and $k\le K=N^{o(1)}$, then $y\le\sqrt{K/c}$, and the signed divisor pairs for $k-y^2$ have at most $N^{o(1)}$ choices. Thus each semiprime has at most $N^{o(1)}$ productive integers $a$ in this regime. Uniform sampling from an interval of length $\asymp\sqrt N$ hits one with probability at most $N^{-1/2+o(1)}$. Constructing a productive seed from $N$ without knowing the factor-weighted difference remains open.

One can also bound a systematic guess $a\approx\lambda\sqrt N$. Allow $X^{o(1)}$ real constants $\lambda$ chosen for the size interval, an error $W\ge1$, and $d\ge cN$. For balanced semiprimes, $t=\sqrt{q/p}\asymp1$ must satisfy
$$
       |v t^2-2\lambda y t-u|\le 2yW/p.
$$
At least one complex root of the quadratic lies within $\sqrt{2yW/(|v|p)}$ of $t$. For fixed $p,k,y,u,v,\lambda$, the possible integers $q=pt^2$ lie in at most two intervals containing a total of $O(1+\sqrt{p yW})$ integers, using bounded $t$. Summing over $p\asymp\sqrt X$ and the subpower choices gives at most $X^{3/4+o(1)}\sqrt W$ targets. In particular, subpower-width windows around fixed fractions of $\sqrt N$ miss almost all balanced semiprimes. An unrestricted arithmetic selector of $a$ is outside this bound.

## Complete searches on fresh inputs

The [protocol](adaptive-norm-protocol.md) fixed the cohort, starting points, multiplier cutoff and comparison before running. Each cell counts distinct targets split at $k\le32$, out of twelve per row. The first three columns exhaust every positive second point for their selected coefficients. The fourth checks the first 64 positions in each modular progression for the earlier four fixed coefficients.

| Bits | Eight nearest squares | One McKee-scale coefficient | Eight seeds with $a\le\sqrt N/2$ | Previous fixed window |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 12 | 10 | 6 | 8 |
| 28 | 9 | 3 | 0 | 4 |
| 36 | 3 | 1 | 0 | 0 |
| 44 | 1 | 0 | 0 | 0 |

At 44 bits the successful target was $N=13{,}025{,}125{,}407{,}421$. Taking $a=3{,}609{,}032$ gives $d=13{,}430{,}397$. Already at $k=1$, $x=3{,}373{,}411$ and $y=350$ satisfy the equation and produce a modular root different from $\pm a$. Across all 48 targets, the first-point gcd and the coordinate gcds supplied zero factors. The independently implemented enumeration reproduced every primitive unit representation and all first-split multiplier thresholds for the 1,007 labels tested. Supplying the factor-informed positive control gave a split by $k=2$ on all 48 targets.

Total modular square-root queries and subsequent integer square tests were respectively 12,288 and 35,335 for the eight nearest squares, 1,536 and 603 for the McKee-scale coefficient, 12,256 and 1,937 for the deep seeds, and 6,144 and 319,530 for the fixed coefficients. Duplicate deep seeds on one input are searched once. Every query for an adaptive coefficient uses SymPy's general modular square-root routine, which can factor that coefficient internally. The fixed small moduli allow reuse. These operation counts compare candidate yields only. They do not establish an end-to-end timing improvement over any factoring algorithm.

After the blind runs, a separate diagnostic used the known factors to enumerate **all** productive deep seeds for $a\in[1,\lfloor\sqrt N/2\rfloor]$, using the signed divisor-pair identity above. At 44 bits it found 179 productive seeds among 22,085,045 possible input-seed pairs, with 14 or 15 per input. At 20 bits it found 180 among 5,369, with 15 per input. Thus every test input had good seeds at both sizes. The factor-blind deep selector found zero of the 44-bit cases. This last diagnostic measures how many solutions exist and uses the factors only after the search.

[Factor-blind search and summary](check_adaptive_norms.py) · [Independent verification and full deep-seed census](verify_adaptive_norms.py) · [Raw records](../raw/smoothenum/adaptive_norms.jsonl)

From an environment with Python, gmpy2, python-flint and SymPy, run from the repository root.

~~~sh
study=experiments/polylog_factoring_2026_11_30
python3 -B "$study/check_adaptive_norms.py" > /tmp/adaptive_norms.jsonl
python3 -B "$study/check_adaptive_norms.py" /tmp/adaptive_norms.jsonl
python3 -B "$study/verify_adaptive_norms.py" /tmp/adaptive_norms.jsonl
~~~

## The full multiplier interval contains at most two useful primitive multipliers

The follow-up took McKee's full interval and selected a prime $d$ near $N^{2/3}$. A prime label makes a supplied multiplier especially cheap to check. Compute the root of $kN$ modulo $d$ by a randomized polynomial-time finite-field square-root algorithm and try both signs. Each progression for $x$ has at most $1+\sqrt{kN}/d=O(1)$ candidates at this scale for $k\le\sqrt{4d/3}$. Thus **given such a label**, efficient prediction of one useful multiplier would suffice. McKee's reduced-form theorem guarantees existence subject to the preliminary checks. The small-multiplier bound above leaves open predicting an input-dependent large one. [McKee, §§2–4](https://doi.org/10.1112/blms/28.4.351)

Two necessary local tests are that $k$ be a square modulo $d$ and that $-d$ be a square modulo $k$. For the first test use $N\equiv a^2\pmod d$ and $\gcd(a,d)=1$. For the second, primitivity implies $\gcd(y,k)=1$ since a prime dividing $y$ and $k$ must divide $x$. After the original blind tests we fixed a fresh 32-target census. The following totals count input-multiplier pairs over the inputs where the prescribed search found a prime label.

| Bits | Prime labels among 8 inputs | Full range | Passed first local test | Passed both local tests | Useful primitive multipliers |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 8 | 3,437 | 1,806 | 406 | 10 |
| 32 | 8 | 18,328 | 9,253 | 1,751 | 9 |
| 40 | 8 | 105,030 | 52,902 | 9,580 | 9 |
| 48 | 7 | 518,383 | 260,684 | 35,994 | 8 |

One 48-bit input had no prime label in the 128 allowed positions. Among the 31 successful label searches, 26 labels had one productive primitive multiplier and five had two. There were zero incidental seed or coordinate gcds. Verification after the search used the synthetic factors to reconstruct every productive point via its modular root and used independent prime-power criteria to recount the local survivors. [Blind census and verification](census_mckee_multipliers.py) · [Raw output](../raw/smoothenum/mckee_multiplier_census.jsonl)

**Why one or two?** For $N=pq$ with distinct odd primes and $a$ a unit, take the mixed root $r$ equal to $a\bmod p$ and $-a\bmod q$. The other mixed root is $-r$. By changing the sign of $x$ when necessary, every productive primitive point lies in one lattice $x\equiv ry\pmod N$. In the coordinates $(x,\sqrt d\,y)$ its determinant is $N\sqrt d$. Two independent lattice vectors for multipliers $k_1,k_2$ have area at least $N\sqrt d$, while their lengths are $\sqrt{k_1N}$ and $\sqrt{k_2N}$. The acute angle $\theta$ between the lines satisfies
$$
 \sin\theta\ \ge\ \sqrt{d/(k_1k_2)}\ \ge\ \sqrt3/2
$$
throughout $k_i\le B=\lfloor\sqrt{4d/3}\rfloor$. Thus line directions on a half-circle are at least 60 degrees apart. Unless $d=3s^2$, the separation is strictly greater and at most two directions fit. Each direction has at most one primitive point up to overall sign. Even in the equality case, three lines must be spaced exactly 60 degrees apart, and equality then forces all three multipliers to equal $B$. Consequently **there are at most two distinct productive primitive multipliers for every admissible coefficient** in this semiprime setting. Scaled repetitions of a primitive point can give more multiplier values if primitivity is dropped. The area argument is the elementary geometry behind Gauss reduction. [Kannan, §2.5](https://cs-www.cs.yale.edu/homes/kannan/Papers/annualreviews.pdf)

If two productive lines occur, $|x_1y_2-x_2y_1|=N$ because it is a positive multiple of $N$ and at most $B N/\sqrt d<2N$ in absolute value. Their dot product in scaled coordinates is also divisible by $N$, since $r^2\equiv-d\pmod N$. Writing $h=(x_1x_2+d y_1y_2)/N$ gives $k_1k_2=d+h^2$. In particular both multipliers lie between $d/B$ and $B$. A primitive split below $d/B$ is the only productive direction in the full interval. The verifier checks the determinant and dot product on every two-point case.

~~~sh
study=experiments/polylog_factoring_2026_11_30
python3 -B "$study/census_mckee_multipliers.py" > /tmp/mckee_multiplier_census.jsonl
python3 -B "$study/census_mckee_multipliers.py" /tmp/mckee_multiplier_census.jsonl
~~~

The [quartic class and multiplier ranking study](mckee-quartic-coverage.md) tests what can be predicted from this sparse interval. It gives an exact class count for each candidate and a direct generator for the highest-ranked ones.
