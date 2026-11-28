# Searching windows on factor-bearing cubic determinant edges

The [auxiliary-prime theorem](shanks-exceptional-classes.md) gives a polynomial-time certificate that a particular finite edge contains a proper gcd. This note tests how much of that edge can be searched in polynomial bit time, proves a sharper bound for the matched random-lattice control, and gives a limit on using fixed fractional positions on the earlier public edge.

## A quarter-power window can be searched completely

Assume $n=pq$ with the two distinct primes in the same dyadic interval. One coordinate along a finite edge has readings $a+sj$ at integer positions $0\le j\le K$. Remove common whole powers of $n$ from $a,s$, unless both are zero. A proper gcd of the slope with $n$ is immediately a factor. A slope divisible by $n$ leaves a constant residue. Otherwise invert $s$ modulo $n$. For any integer block centered at $c$ with radius $R$, a prime divisor of a reading in the block supplies a root $|y|\le R$ of the monic linear polynomial
$$
                  y+e,\qquad e\equiv c+a/s\pmod n
$$
modulo a divisor at least $L=\lfloor\sqrt n\rfloor\mathbin{\mathrm{div}}2$. This also includes roots at which both primes divide the reading. Check every returned index by ordinary gcd and keep a proper divisor. The test accepts a nonunit slope directly, even if that particular edge position has yet to be identified.

For completeness, take an odd lattice rank $d=2m+1$. Use the coefficient vectors, scaled at $Ry$, of $n^{m-i}(y+e)^i$ for $0\le i<m$ and $y^j(y+e)^m$ for $0\le j\le m$. Their determinant is $n^{m(m+1)/2}R^{d(d-1)/2}$. All combinations vanish modulo the hidden prime to power $m$ at the desired root. The first LLL vector's Euclidean norm is at most $2^{(d-1)/4}$ times the determinant to power $1/d$. Its associated polynomial must vanish over the integers if that norm times $\sqrt d$ is below $L^m$. This is the repository's existing affine-hint lattice and exact parameter test. [Repository affine decoder](../../src/trackE/coppersmith.py) · [Coppersmith](https://research.ibm.com/publications/small-solutions-to-polynomial-equations-and-low-exponent-rsa-vulnerabilities) · [Howgrave-Graham, Approximate Integer Common Divisors](https://cr.yp.to/bib/2001/howgrave-graham.pdf)

Choose $d$ odd with $\log_2n\le d\le\log_2 n+3$. Solving the inequality gives
$$
       R < \frac{L}{\sqrt2\,d^{1/(2m)}}\,n^{-(m+1)/(2d)}.
$$
For sufficiently large $n$ the right side exceeds $n^{1/4}/16$, using $L\ge\sqrt n/3$, $n^{-1/(4d)}\ge2^{-1/4}$ and $d^{1/(2m)}\le\sqrt3$. Small $n$ can be handled directly. The algorithm tries odd ranks in order, uses the first one satisfying the exact integer inequality, and extracts the integer roots of the first polynomial by polynomial factorization over the rationals. The rank is $O(\log n)$ and every basis entry has polynomial bit length. LLL and rational polynomial factorization are polynomial-bit-time operations. Cover any interval of $O(n^{1/4}\operatorname{polylog} n)$ consecutive positions by polynomially many such blocks. The conclusion covers every ordinary proper gcd in those windows, irrespective of how deep they are inside the full edge. [Lenstra, Lenstra and Lovász](https://doi.org/10.1007/BF01457454)

The implemented menu takes radius $\lfloor n^{1/4}\rfloor$ around the two endpoints and the integer midpoint on **every** finite edge, merges overlaps, and checks singleton vertices. These are three chosen windows per edge. One can supply other centers to the same progression routine. In a long unit-step progression the first $2\lfloor\sqrt n\rfloor+2$ steps suffice for existence. Covering that entire prefix by the rigorous blocks costs $n^{1/4+o(1)}$ bit operations. General deterministic factoring already has a better exponent. [Harvey, An exponent one-fifth algorithm for deterministic integer factorisation](https://arxiv.org/abs/2010.05450)

## A fixed-index bound for the full uncompressed chain

Fix a two-dimensional integral lattice of determinant $D$ in positive sector coordinates. For a point $(X,Y)$ anywhere on a finite edge, choose its primitive decreasing lattice step $(A,-B)$, with $A,B>0$. The consecutive lattice points form a basis, so
$$
                            D=XB+YA.                                                \tag{1}
$$
Conversely those two vectors determine the lattice. Up to $D^{o(1)}$ factors, **at most $D/p$ distinct index-$D$ lattices** have any finite-edge point with $p\mid XY(X+Y)$, provided a hit is possible. More precisely the bound is $O((D/p)\max_{1\le v\le 2D}\tau(v)^2)$ with an absolute implied constant. The isolated positive vertex case is included.

If $p\mid X$, the summand $XB$ is a positive multiple of $p$ below $D$. For each value $v$ there are at most $\tau(v)\tau(D-v)$ ordered factorizations of the two summands. The same applies to $p\mid Y$. For $p\mid X+Y$ with $A>B$, use $D=B(X+Y)+(A-B)Y$. From both ordered factorizations one recovers $B,X+Y,A-B,Y$ and hence the original quadruple. For $B>A$ exchange the two coordinates. If $A=B$, write $S=X+Y=D/A$. When $p\mid S$, the choices of $A$ are divisors of $D$ at most $D/p$. For a fixed $A$, varying $X$ modulo $A$ already covers every lattice since adding $(A,-A)$ preserves it. This is a count of different lattices, allowing a single aligned edge to contain many dividing points. For an isolated vertex an HNF $(h,c),(0,b)$ has $hb=D$ and either $c=0$ or $c\mid b$. This follows from the first and last positive vectors on its continued-fraction chain. There are at most $O(\tau(D)^2)$ such HNFs, and a hit requires $p\le h+b\le 2D$.

The exact same count covers nonzero dividing slope coordinates. For $p\mid A$ or $p\mid B$ use (1) and for $p\mid A-B\ne0$ use its rewritten form. Thus declaring a proper slope gcd a success does not circumvent the bound. In the rank-one congruence lattices $a+br=0\pmod d$ the map from slopes $r\bmod d$ to image lattices of determinant $D=3d$ is injective in each sector. Summing over the three sectors and both hidden primes yields a success probability $n^{-1/2+o(1)}$ for a uniform residue $r\bmod d$ and $d\le n^{O(1)}$, even when the complete uncompressed boundary is inspected. Any common scale coprime to $n$ leaves the same divisibility test. The result also holds for the uniform distribution on all index-$D$ lattices, since their number is $\sigma_1(D)\ge D$. Earlier work proved this exponent only for the vertices of the fixed-index orientation control. Applying the calculation at each index and summing over cubic ideals would lose a factor of the index. The available upper bound for a **uniform genuine cubic class** and its complete boundary remains $n^{-1/4+o(1)}$. [Earlier proof](shanks-determinant-count.md) · [Welsh on actual cubic orientations](https://arxiv.org/abs/2008.00538) · [Bettin and Drappeau on Euclidean costs over rational inputs](https://arxiv.org/abs/1903.00457)

## Fixed fractional positions on the public edge

On the earlier public face, $0<Y<n$, $Y\equiv-n\pmod3$, and a proper gcd of $Y$ suffices. Consider all pairs $p,q\in[P,2P]$. For each public real $\alpha$ shared across the cohort, suppose one probes every $Y$ with $|Y-\alpha n|\le H$. If $p\mid Y$, write $Y=kp$ with $0<k<q$. The reduced fraction $k/q$ lies at distance at most $H/P^2$ from $\alpha$. Two distinct reduced fractions with denominators in this range are separated by at least $1/(4P^2)$. Hence at most $1+8H$ different prime cofactor denominators can occur. The same reasoning with $p,q$ exchanged covers both ways to hit. This works for rational, algebraic irrational or arbitrary real centers, even if the centers depend on the dyadic band.

By the prime number theorem, $S$ such centers can succeed on at most an $O(S(1+H)\log P/P)$ fraction of the cohort. At quarter-power width even polynomially many fixed centers cover at most $n^{-1/4+o(1)}$ of these semiprimes. The order of this coverage bound is tight up to logarithms for $1\le H\le P$. One of $p,2p$ is on the public face, and its fraction of $n$ lies in $[1/(2P),2/P]$. A grid across just this short interval with spacing $H/(4P^2)$ therefore guarantees a hit with $O(1+P/H)$ centers. Uniform coverage with only polylogarithmically many quarter-power windows requires selection depending more specifically on $n$ than a common set of fractional positions. The auxiliary-class endpoints and midpoints do depend on $n$ and fall outside this exclusion. Worley-type results describe related individual rational approximants through continued fractions. The dyadic count here needs only the determinant separation of two reduced rationals. [Worley, Estimating $|\alpha-p/q|$](https://doi.org/10.1017/S1446788700033486) · [Public edge and restricted totatives](shanks-determinant-flags.md)

## Experiments

The old high auxiliary prime powers and the new large split-prime draws use the same exact least-ideal routine. The window decoder receives only $n$ and the lattice. For the separate full-edge column, the check uses the known fixture primes to solve the linear congruence along each edge. This gives a reference for existence on unsearched portions. The controls use the same $g,d$, the same random seed as the previous study and 64 independent residues. These small inputs fall below the fixed direct-search cutoff per block. Larger planted fixtures below exercise the actual LLL path.

| Original power-class inputs | Vertex hits | Three-window hits | Full-edge hits | Control hits, vertices / windows / full |
|---|---:|---:|---:|---:|
| Four at 70747 through 77837 | 3/4 | 4/4 | 4/4 | 229 / 256 / 256 of 256 |
| Earlier 31-bit stress | 0/1 | 1/1 | 1/1 | 1 / 13 / 16 of 64 |
| Six at 26 bits | 1/6 | 3/6 | 6/6 | 50 / 270 / 291 of 384 |
| Six at 32 bits | 0/6 | 1/6 | 6/6 | 8 / 81 / 110 of 384 |

For the 31-bit input $2144435927$, one reading is $5560712877680864474+6045952267735086741j$. At $j=193$ its ordinary gcd is 32771. For $2155139131$, the 32-bit hit occurred at $j=190$ and gave 64951. All 25 earlier power-class inputs had a longest-edge tangent $a+b\theta$ with $|F(a,b)|=m[O:U]$. The full ideal identity $(a+b\theta)U^{-1}=A$ also held in every case, checked by comparing three canonical basis rows. All 25 gave the length-and-unit-slope certificate without using the hidden primes. A power modulus can give a tangent whose two coefficients share the auxiliary prime, even when it is primitive in the determinant lattice.

For a separate sampler using certified large primes and seed $81173+n$, all eight inputs (70747, the first 26-bit input and all six 32-bit inputs) had a factor-bearing long edge. The windows produced a factor on the first two and on zero of the six 32-bit inputs. There were 56 to 589 integer proposals before accepting the first split prime. Where supplied, fixture primes are used only by the oracle existence check. A slope gcd is identified separately in the output with position `None`. In particular the large-prime draw for 70747 exposed a factor in a slope. A fresh large prime is optional, and the selection function repeats independent draws until it has an input-verifiable certificate.

Independent tests cover all 3,276 planar HNFs of index at most 63, checking 16,019 uncompressed chain points against the determinant representation. They check 510 signed or scaled progressions and 876 finite-face and interval cases. On planted 127-bit and 255-bit inputs the LLL routine located a hidden proper divisor in blocks of 451,452,825 and 1,938,975,120,585,633,119 positions and also returned empty for independently constructed no-hit blocks of those sizes. These two instances verify the decoder on an actual large block. Their planted positions are not evidence that the native class selection localizes a factor.

The implementation uses python-flint and SymPy. From the repository root, with this directory denoted by `run`, the following reproduce the tests.

```sh
run=experiments/polylog_factoring_2026_11_27
PYTHONPATH=. python "$run/check_shanks_edge_windows.py"
PYTHONPATH=. python "$run/shanks_edge_windows.py" --controls 64 2144435927:32771 2155139131:33181
PYTHONPATH=. python "$run/shanks_edge_windows.py" --prime-seed 81173 70747:263 33898313:4241 2149846243:32909 2153043203:33049 2155139131:33181 2157708871:33317 2160218119:33457 2162868427:33599
```

Supplying only the integer runs the search without the oracle. The `--sample-prime` option uses operating-system randomness for a fresh trial. The original 25 inputs and the formulas for the two six-input cohorts are listed in the earlier experiment. [Edge-window implementation](shanks_edge_windows.py) · [Independent checks](check_shanks_edge_windows.py) · [Input cohorts](shanks-determinant-experiment.md)

## Larger exact class certificates

The binary fan returned the same canonical least-index ideal as the unrestricted three-dimensional routine on all 25 earlier prime-power inputs. The independent box certificate succeeded on 24 of the 25. At 35 the explicit guard was too conservative and the unrestricted algorithm confirmed the answer. The four dyadic fallback cases at 143, 437, 72899 and 77837 took respectively 201, 237, 831 and 762 box checks. On the 60-bit and 92-bit sampled-prime inputs, both independent minimum algorithms agreed and the fast certificate needed just three boxes each. Both had certified long edges and both missed in the three windows. The 92-bit input was $2475880122009208884673867151$ and the search radius was 7,053,950 positions at each center. [Binary-minimum certificate](shanks-exceptional-classes.md#certifying-the-two-dimensional-answer-without-the-general-minimum-solver)

Four further scale fixtures use $p=\operatorname{nextprime}(2^{b-1}+1234567)$, $q=\operatorname{prevprime}(2^b-7654321)$, with $b=64,128,256,512$. The harness verifies primality before passing only $pq$ to the native construction. These runs used the original high auxiliary prime powers, the binary fan, and the independent three-dimensional box certificate. They exercised class and edge certification only.

| Input bits | Auxiliary modulus bits | Exact least index bits | Finite edges and singleton faces | Certified long edges | Longest certified lattice length, bits |
|---:|---:|---:|---:|---:|---:|
| 127 | 511 | 886 | 461 | 2 | 378 |
| 255 | 1022 | 1777 | 910 | 2 | 768 |
| 511 | 2047 | 3575 | 1780 | 2 | 1529 |
| 1023 | 4093 | 7156 | 3584 | 2 | 3064 |

All four minima were independently certified by three boxes. The 1023-bit run took about two seconds on the test machine, excluding fixture generation. The output on that run was a certified edge, with no factor extraction attempted. To reproduce these cases add `--scale` to the independent test command. To run the accelerated search on a supplied integer use `--binary`; `--certify-only` omits the edge-window searches. A failed binary certificate is reported explicitly. The `select_certified_prime_edge` function falls back to the general minimum solver when necessary.
