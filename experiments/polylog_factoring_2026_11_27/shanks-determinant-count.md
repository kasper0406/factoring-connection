# Counting genuine cubic ideals whose planar vertices meet a hidden prime

Let $n=pq$ be squarefree and coprime to 6, $t=(n^5-3)/2$, and $O=\mathbb Z[\theta]$ as in the [determinant identity](shanks-determinant-flags.md). Fix any constant $C$. Uniformly for $1\le Y\le n^C$ and either prime $p\mid n$, the number of primitive integral ideals of index at most $Y$ for which **any positive-sector hull vertex** has **any of its three readings divisible by $p$** is
$$
                            \le (Y/p)\, n^{o(1)}.                                \tag{1}
$$
It suffices that the point be free of a nontrivial lattice midpoint in its open sector. The theorem includes ramified primes of the cubic order in the ideal index and allows noninvertible ideals. The $o(1)$ is as $n\to\infty$ with $C$ fixed. The proof counts all these incidences with multiplicity, so it also bounds their total number.

## Count in one sector

The sector coordinates are positive $X,Y'$ with third absolute reading $X+Y'$. If a point in a planar lattice of determinant $D_0$ is free of a midpoint, the rectangle $(-X,X)\times(-Y',Y')$ contains no nonzero lattice point. Minkowski gives $XY'\le D_0$. This includes the two tips adjacent to the omitted axes.

For any $M\ge1$, the number of positive integer pairs with $XY'\le M$ is $O(M\log(2M))$. Requiring that $p$ divide at least one of $X,Y',X+Y'$ gives $O(M\log(2M)/p)$. For the first two conditions sum over multiples of $p$. For the third take the smaller coordinate $j$. The larger coordinate is at least $p/2$, so $j\le2M/p$. For each $j$ there are at most $1+M/(jp)$ choices in the required residue class. Summing over $j$ absorbs the extra 1 even when $M$ is small compared with $p$. Each sector map from coefficient pairs is injective, so these upper bounds apply to coefficient pairs as well.

## Multiplicity of a fixed planar lattice

For a primitive ideal $U$, its planar data are
$$
   L=g\{(a,b):a+br=0\pmod d\},\qquad f(r)=0\pmod d,\qquad [O:U]=g^2d.
$$
For each fixed triple $(g,d,r)$ there are at most $g\tau(g)$ possible ideals $U$. This follows from the cubic ideal HNF, including degeneracies in the ramified case. Here is a direct check. A basis of $U$ has the form
$$
        gd,\quad g(\theta-r),\quad W=\theta^2+s\theta+v,
                 \qquad 0\le s<g,\quad 0\le v<gd .
$$
The projection to the quadratic coefficient is onto by the index argument in the determinant note. Multiplying the middle basis element by $\theta$ and subtracting $gW$ gives $v\equiv-(s+r)r\pmod d$. Next,
$$
       \theta W-(t+s)W=(t+3+v-(t+s)s)\theta+1-(t+s)v .
$$
Its linear coefficient fixes $v\pmod g$. Its evaluation at $r$ must be zero modulo $gd$ because the result lies in $L$. Thus two admissible $v$ for the same $s$ differ by a multiple of $\operatorname{lcm}(g,d)$ annihilated by $r-t-s\pmod {gd}$. There are at most $\gcd(g,d,r-t-s)$ choices. Summing over $s\bmod g$ gives at most $g\tau(g)$ by the divisor bound on a gcd sum. Welsh's equations (68)–(79) give the full ideal constraints. This inequality only needs the three necessary conditions above. [Welsh, Parameterizing roots of polynomial congruences](https://arxiv.org/abs/2008.00538)

## Sum over the possible roots and indices

Write a vertex of $L$ as $g(a,b)$ and let $k=\gcd(a,b)>0$, $(a,b)=k(A,B)$. In the normalized lattice $L/g$ the sector determinant is $3d$. Hence the sector coordinates of $(A,B)$ have positive product at most $M=3Y/(gk)^2$. The number of such pairs is $O(M\log(2M))$ for $M\ge1$ and zero otherwise. If $p\nmid gk$, a hit forces one of the sector readings of $(A,B)$ to be divisible by $p$ and saves a factor $p$ in this estimate.

For each fixed $(a,b)$, an admissible $d$ divides the nonzero integer
$$
          F(a,b)=(-a)^3-t(-a)^2b-(t+3)(-a)b^2-b^3 .
$$
Indeed $a+br=0\pmod d$ and $f(r)=0\pmod d$. Irreducibility of $f$ gives nonvanishing for all nonzero $(a,b)$, including $b=0$. The coordinates are polynomially bounded because both normalized sector coordinates are positive and their product is at most $3Y$. Therefore $|F(a,b)|\le n^{O_C(1)}$ and the number of possible $d$ is $n^{o(1)}$ by the elementary divisor bound. For a fixed $d$, the linear congruence $br=-a\pmod d$ has at most $k$ solutions whenever soluble, since $\gcd(b,d)$ then divides $\gcd(a,b)$. This argument survives arbitrary prime powers in $d$.

Multiplying the point count by $n^{o(1)}k g\tau(g)$ bounds the number of incidences for each $(g,k)$. Absorbing logarithms and divisor factors, the sum is at most a constant times
$$
 Y n^{o(1)}
 \sum_{gk\le \sqrt{3Y}}\frac{1}{gk}
 \begin{cases}1/p,&p\nmid gk,\\1,&p\mid gk.\end{cases}
$$
The unrestricted harmonic sum is polylogarithmic. Summing over $p\mid g$ or $p\mid k$ contributes another polylogarithm divided by $p$. There are three sectors. This proves (1).

An immediate version only counts moduli. Among integers $D\le d<2D$ for $1\le D\le n^C$, at most $(D/p)n^{o(1)}$ admit **even one** cubic root whose unscaled lattice has a splitting vertex divisible in one reading by $p$. Apply (1) to the root ideals of indices below $2D$, with $g=1$. This bounds density among all moduli in the interval. Conditioning a search on a specially constructed sequence of moduli can change that density.

## Consequences for choosing classes and slopes

Each real-embedding relative minimum in an invertible class gives a primitive ideal of index at most $\Delta=t^2+3t+9$. The bound follows by applying Minkowski to the embedding box at the minimum, whose interior contains no nonzero ideal vector. Every such ideal represents a single class. By (1) and its version with $q$, at most $\Delta(1/p+1/q)n^{o(1)}$ classes have any first relative minimum admitting a dividing planar vertex. A proper gcd after stripping powers of $n$ still requires divisibility in the original nonzero reading. The primitive generator on an excluded axis can only give a dividing nonzero reading at $p>3$ if $p\mid gd$, since that generator in $L/g$ is a fixed primitive axis direction multiplied by a divisor of $d$. In that case $p\mid[O:U]$. Integral invertible ideals of this kind contribute at most $(\Delta/p)n^{o(1)}$ by dividing out one of the three ideals of norm $p$. Thus including primitive axis generators preserves the bound. The class number satisfies $|\mathrm{Pic}(O)|\ge n^{10-o(1)}$ and $\Delta\asymp n^{10}$. A uniform class succeeds with probability at most $n^{-1/2+o(1)}$ on balanced semiprimes, even after testing all of its relative minima. A polylogarithmic number of uniform trials obeys the same asymptotic upper bound. Independence of trials is unnecessary. [Relative minima and local count](shanks-class-sampling.md) · [Class-number proof with nonmaximal orders](shanks-short-class-summands.md)

The orientation control in the experiment fixes $g,d$ and replaces the cubic root by a uniform residue $r\bmod d$. Assume $g$ is coprime to $n$, or divide out its common powers of $n$ when this makes it coprime. For an admissible $(a,b)$ put $s=\gcd(b,d)$, so $s\mid a$. Its inclusion probability is $s/d$. Divide both coordinates by $s$. Their three sector images satisfy $XY'\le3d/s^2$. If $p\nmid s$ one of those three readings must still be divisible by $p$. The sector count and the weight $s/d$ thus give $O(\log(2d)/(sp))$. When $p\mid s$, drop the divisibility condition and get $O(\log(2d)/s)$. Summing over $s\mid d$ and the three sectors bounds the chance of a vertex hit at $p$ by $O(\tau(d)\log(2d)/p)$. This estimate is uniform in $d$ and does not require it to be a cubic ideal index. The two bounds account for different sampling procedures. The distribution of the minimum of a particular Hensel-lifted auxiliary class remains the unresolved case.

## Even the discarded collinear points are rare for a uniform class

A weaker exponent covers a strictly larger search. Let $1\le T\le n^{O(1)}$ be an integer. Among all primitive cubic ideals of index at most $Y$, at most $(Y/T)n^{o(1)}$ have a finite positive-sector edge of lattice length at least $T$. Furthermore, at most
$$
                 Y\left(\frac{1+T}{p}+\frac1T\right)n^{o(1)}                     \tag{2}
$$
have **any point on any finite edge**, endpoints included, with a reading divisible by $p$. Include the single vertex when the hull has no finite edge. The finite chains comprise all componentwise minimal points in their positive sectors. Indeed each consecutive uncompressed pair spans a unimodular cone. An interior combination dominates a boundary point, and every point on the finite chain lies on a line with positive supporting normal. Along the two unbounded horizontal and vertical rays only their endpoints are componentwise minimal.

To prove the length bound, divide the whole lattice by $g$ as above. In sector coordinates the determinant becomes $D_0=3d$. Write an oriented edge as
$$
 (X_0,Y_0)+j(A,-B),\qquad 0\le j\le K,\qquad A,B>0 ,
$$
where $(A,-B)$ is the **primitive lattice step** and $K$ the number of such steps. Consecutive uncompressed points are a basis, so
$$
                    X_0 B+Y_0 A=D_0,\qquad KAB\le D_0.
$$
The second inequality uses $Y_0-KB>0$. This holds for the two clipped tips as well. A long edge with $K\ge T$ thus furnishes a nonzero lattice vector with positive magnitudes $AB\le3d/T$. Its preimage is some $(a,b)$ in the root lattice (2) of the determinant note with the factor $g$ removed. Repeat the divisor and ideal-extension count above for this tangent vector. This uses $M=3Y/[T(gk)^2]$, allows the second sector coordinate to be negative, and imposes no divisibility condition on the vector. The unsieved positive hyperbola count and the harmonic sum give $(Y/T)n^{o(1)}$. The proof still counts a direction on one of the other public axes because the two edge increments $A,B$ themselves are strictly positive and the binary cubic has no rational zero.

At a point $j$ steps from the first vertex,
$$
 (X_0+jA)(Y_0-jB)\le X_0Y_0+j A Y_0\le(1+j)D_0 .
$$
The first term is bounded by the midpoint argument at the vertex, and the second by the determinant identity. Reversing the edge gives the bound with $K-j$ as well. For faces shorter than $T$ every point therefore lies in the enlarged hyperbola $XY'\le(1+T)3d$. Repeat the proof of (1) with $M=3(1+T)Y/(gk)^2$. The sieved count of points on the short faces is at most $Y(1+T)n^{o(1)}/p$. Adding the long-edge estimate proves (2). The long-edge term counts ideals witnessing an event, irrespective of how many interior hits each long edge contains.

Take $T=\lceil\sqrt p\rceil$ in the analysis. No factor is an input to the implemented algorithm. For balanced $n=pq$, the probability that a uniform invertible class has **any first relative minimum and any componentwise minimal second comparison** yielding a proper gcd is at most $n^{-1/4+o(1)}$, including the primitive axes by the earlier argument. This result permits inspection of the entire uncompressed finite chains, even if the search has no running-time limit. It coexists with the deterministic guaranteed hits in the long public face because that face comes from a specifically chosen class. Neither the bound nor the exact whole-face count supplies an efficient way to find its hidden interior points.
