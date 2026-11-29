# What survives in a multiplication count modulo two

Two recent sources address different parts of the factoring question. The November 26 multilevel-descent preprint explicitly uses GRH for primitive Dirichlet characters in Theorem 1.2. It reports expected time $L_N[1/3,2.97]$ by allowing smaller searches for relations and a bounded smoothness test. The exponent still comes from the cost of generating and combining relations. The October divisor-prefix work of Rudich and Rousseau instead builds a network that counts assignments to binary multiplication with some bits prescribed, with reported deterministic time $N^{o(1)}$. The repository previously examined this construction and its low/high bit cut over $\mathbb F_3$. Here we ask what changes at that cut when only the parity of the answer is required. [Multilevel descent, Theorems 1.1–1.2](https://crypto.sjtu.edu.cn/factoring.pdf#page=3) · [Rudich and Rousseau, §4](https://hexagonmath.org/pdf/2610.00600v1#page=4) · [Previous cut analysis](../../notes/shared_collision_nov26.md)

## Where parity suffices

For an odd distinct semiprime $N=pq$, $p<q$, and $2\le K\le\lfloor\sqrt N\rfloor$, define

$$D_N(K)=\#\{(d,e)\in\mathbb Z_{>0}^2:de=N,\ 2\le d\le K\}.$$

Its only possible witness is $(p,q)$. Thus $D_N(K)\bmod2={\bf1}_{p\le K}$ throughout the public interval, even when $q\ge 2p$. Bisection takes $O(\log N)$ queries. With unique internal wire assignments this is already a parity question about an ordinary multiplication circuit. An unweighted schoolbook circuit has polynomial size in the bit length and supplies such an encoding. Reductions that duplicate satisfying assignments need separate normalization before reduction modulo two. On the odd-weight threshold interval of the [subset-count test](binomial-code-parity.md), its bit is exactly $1-D_N(K)$. This is a specialization of known divisor-prefix counting.

## A large identity submatrix over every field

Fix an odd target $N$, an integer $h\ge3$, and $m=2^h$. Consider just the arithmetic relation $de\equiv N\bmod m^2$ for $0\le d,e<m^2$. Split $d=u+ms$ and $e=v+mt$ with all four variables in $[0,m)$. Form a zero-one matrix with row $(u,v)$, column $(s,t)$, and the entry indicating that congruence. For at least one fixed $s$ its columns $(s,t)$ contain an identity submatrix, after row and column selection, of order at least

$$\left\lceil \frac{m}{4(h-1)}\right\rceil.$$

In particular the matrix has at least this rank over $\mathbb F_2$. The previous Fourier proof over $\mathbb F_3$ gives a larger bound there, but its character sum at zero is $m$, which vanishes in characteristic two. The proof below counts intersections of lines using ordinary integers before extracting the same zero-one submatrix in any characteristic.

Only odd $u$ contribute. For each one fix $v=Nu^{-1}\bmod m$ in $[0,m)$. The column equation is then

$$t=a_u s+b_u\bmod m,\qquad a_u=-Nu^{-2},\qquad b_u=((N-uv)/m)u^{-1}\pmod m.$$

The odd squares modulo $2^h$ are precisely the units equal to $1\bmod8$. Indeed, squaring on the odd units has a kernel of order four for $h\ge3$ and all its values are $1\bmod8$. Hence the slopes form one residue class modulo eight. Select one row per distinct slope, giving $L=m/8$ lines. Their intercepts can be arbitrary for the following argument.

For each fixed line and each $3\le j<h$, there are $2^{h-j-1}$ other slopes whose difference has 2-adic valuation $j$. Two lines with such slopes can agree at at most $2^j$ values of $s$, by solving one linear congruence. Summed over all $s$, the number of ordered collisions with this fixed line, including its $m$ self-collisions, is therefore at most

$$m+\sum_{j=3}^{h-1}2^{h-j-1}2^j=m(h-1)/2.$$

Let $c_{s,t}$ be the number of selected lines taking value $t$ at $s$. Some $s$ has $\sum_t c_{s,t}^2\le L(h-1)/2$ by averaging. Since $\sum_t c_{s,t}=L$, Cauchy–Schwarz gives at least $2L/(h-1)$ distinct occupied $t$. Take one row for each of these $t$ and restrict to the corresponding columns with this same $s$. Each selected row has a single one at its own column. This proves the claim. Line-intersection counting over rings of prime-power order is a classical technique in the Kakeya literature. [Hickman and Wright on restriction and Kakeya over the integers modulo $N$](https://arxiv.org/abs/1801.03176)

## What the bound means for the search

A follow-up implements an interval search that retains the exact curve and the low-bit constraint together. It compares splitting by residue with splitting by location, and proves a curvature bound for searches that visit each candidate integer level. [Coupled divisor block tests](coupled-divisor-blocks.md)

An exact linear summary across this *particular* low/high split, able to answer every boundary assignment for the modular multiplication relation, requires exponentially many coordinates in $h$. Reducing the final count modulo two leaves this obstruction in place. Each individual entry is still computable in polynomial time.

At the other extreme, enforce the entire integer equality and the range $2\le d\le K\le\sqrt N$ before taking a cut through the operand bits. The resulting assignment table has at most one nonzero entry. Every such flattening has rank at most one. Computing a location for that entry would recover a factor, and even testing if it exists supplies the desired oracle. The rank calculation leaves open ways to interleave the magnitude and modular constraints, as well as nonlinear representations and algorithms that compute only the contracted scalar. A proposed shortcut can thus be tested on whether it evaluates a bounded scalar while retaining both kinds of constraints at intermediate steps.

The [direct checker](check_parity_multiplication_cut.py) constructs columns by modular inversion of each full first operand. It verifies the minor bound for every odd target modulo $64,256,1024$ and tests the individual entries of the reported minors in these cases. For target $13231$, the largest minor it finds with one representative per slope and a single fixed $s$ has order $16,64,249$ at half widths $7,9,11$, respectively. The tests use public inputs throughout.
