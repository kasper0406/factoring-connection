# Error tolerance from several independent elliptic curves

For a balanced semiprime $N=pq$, $5\le p<q<2p$, write $T(E)=q a_p(E)+p a_q(E)$ for the signed integer trace combination. On large inputs it is the centered residue of the earlier $G$. A single estimated multiple of $q$ admits the familiar $N^{1/4-\epsilon}$ error bound. Several independent curves let us tolerate larger absolute errors. The result below concerns **decoding supplied approximations**. Producing them from public inputs remains open. [Exact trace and twist identities](exceptional-elliptic-sum.md#quadratic-twists-and-the-complexity-of-evaluating-g)

**Claim.** Fix an integer $k\ge2$ and $\epsilon>0$. Choose $k$ independent uniform nonsingular short Weierstrass curves over $\mathbb Z/N$ and fix a common unit $d$ with Jacobi symbol $-1$. Given integer estimates of $T(E_i)$ and $T(E_i^{(d)})$, each within
$$
B\le N^{1/2-1/(4(k-1))-\epsilon},
$$
there is a polynomial-bit-time decoder recovering a factor with probability $1-o(1)$ over the curves as $N\to\infty$. The bound holds for arbitrary errors in that range, including errors correlated across observations. There are $2k$ scalar estimates. The curve sampling can reject singular models by testing the discriminant, and any proper gcd found in sampling already splits $N$. Constants in the running time and the probability bounds can depend on $k,\epsilon$. For integer error bounds below 1 the exact method suffices.

For example three curve/twist pairs allow $N^{3/8-\epsilon}$, four allow $N^{5/12-\epsilon}$, and any fixed exponent below $1/2$ can be reached with sufficiently many *fixed* pairs. This is a sufficient accuracy threshold, with no optimality claim. It uses the distribution of actual elliptic Frobenius traces as the curves vary. The simultaneous rational approximation lattice is classical. Related multivariate approximate-common-divisor algorithms have different sample assumptions and error bounds. [Galbraith–Gebregiyorgis–Murphy, §3](https://eprint.iacr.org/2016/215) · [Cohn–Heninger, Theorem 1](https://arxiv.org/abs/1108.2714)

## Proof

Take the half-sums of the estimates on each pair, and separately take their half-differences. Round down to integers. Since $d$ has opposite local quadratic characters, one entire branch has observations
$$
x_i=q a_i+e_i,\qquad a_i=a_p(E_i),\qquad |e_i|\le B.
$$
Trying both branches avoids learning the orientation. Rounding preserves an integer absolute error bound because the exact halves are integers. Write $H=\lceil2\sqrt p\rceil$ for analysis. Then $|a_i|\le H$, $H\asymp N^{1/4}$ and $q\asymp H^2$. The hypothesis gives $B/q\le H^{-1/(k-1)-\eta}$ for some fixed $\eta>0$ at sufficiently large $N$.

The $a_i$ are independent and satisfy $\sup_t\Pr(a_i=t)\le H^{-1+o(1)}$. Indeed sampling smooth short Weierstrass equations induces the automorphism-weighted curve distribution. Deuring's formula bounds the mass by a constant times the Kronecker class number of $t^2-4p$, divided by $p$, including $t=0$ for prime $p>3$. The class number formula bounds the class number of a negative order discriminant $D$ by $|D|^{1/2+o(1)}$ (bound $L(1,\chi)$ by $O(\log(2|D|))$ and the conductor Euler factors by $|D|^{o(1)}$). Summing over square divisors adds $p^{o(1)}$. This gives the stated uniform atom bound. [David–Koukoulopoulos–Smith, equation (1.5)](https://dms.umontreal.ca/~koukoulo/documents/publications/random_euler_products.pdf)

Choose $\delta>0$ small compared with $\eta$ and $1/(k-1)$. With probability $1-o(1)$, the maximum trace magnitude exceeds $2H^{1-\delta}$ by the atom bound. Move the largest observed $|x_i|$ to position 1. Then $|a_1|\ge H^{1-\delta}$ for large inputs. Also $g=\gcd(a_1,\ldots,a_k)<H^\delta$ with probability $1-o(1)$. Apart from the all-zero case, an integer $d_0\ge H^\delta$ dividing every trace must occur in $[H^\delta,H]$. Each trace has $O(H/d_0)$ possible such values, so the probability is at most $H^{o(1)}\sum_{d_0\ge H^\delta}d_0^{-k}=o(1)$.

For an integer bound $B\ge1$, use the rank-$k$ lattice of vectors
$$
(Bt,\,t x_2-b_2x_1,\ldots,t x_k-b_kx_1),\qquad t,b_i\in\mathbb Z .
$$
Using $t=a_1$, $b_i=a_i$ gives a nonzero vector of norm $O_k(HB)$. In fixed dimension the first LLL vector therefore has norm $O_k(HB)$. For any such vector, $|t|=O_k(H)$. Since $|x_i|\le |x_1|$ and $|x_1|\gg qH^{1-\delta}\gg HB$, also $|b_i|=O_k(H)$ and a nonzero vector requires $t\ne0$. Substituting $x_i=q a_i+e_i$ gives
$$
|a_1 b_i-a_i t|\le W,\qquad W=C_k HB/q
$$
for a fixed sufficiently large constant $C_k$.

With high probability every vector satisfying these bounds has all its determinants $a_1 b_i-a_i t$ zero. For each possible pivot, condition on its trace $a_1$ without conditioning on its selection. Fix $t$ and put $h=\gcd(a_1,t)$. When $h>W$, divisibility by $h$ proves the assertion directly. When $1\le h\le W$, there are $O(W/h)$ possible multiples of $h$ of size at most $W$. For each resulting congruence $a_it\equiv v\pmod{|a_1|}$ there are $O(1+Hh/|a_1|)$ possibilities for $a_i$ in its Hasse interval. Their total for one coordinate is $O(WH^\delta)$. Independence and the atom bound give probability at most $(WH^{-1+\delta+o(1)})^{k-1}$ for the required $k-1$ coordinates. The union over $O_k(H)$ values of $t$ and the fixed $k$ possible pivot positions costs at most
$$
O_k(H)\big((B/q)H^{\delta+o(1)}\big)^{k-1}=o(1).
$$
This eliminates all nonproportional short candidates without a lattice-shape assumption.

Divide the recovered integer tuple $(t,b_2,\ldots,b_k)$ by its coordinate gcd. Up to a common sign the result is $(a_1/g,\ldots,a_k/g)$. Its largest coordinate magnitude $v$ is at least $H^{1-2\delta}$. Divide the corresponding $|x_i|$ by $v$ and round to get an integer $Y$ within $B/v+1$ of $qg$. Choosing $\delta$ small gives $B/v+1<N^{1/4-1/(8(k-1))}$ for large inputs. Hence the known-divisor-size version of univariate Coppersmith applied to $Y+X$ lists the correct signed error in polynomial time, since $q>\sqrt N$. The gcd of $N$ with $qg$ returns $q$ since $1\le g<p$. Use the displayed public cutoff on the radius on both branches and verify all divisors returned, so the cost remains polynomial on atypical samples. This completes the conditional decoding result. [Small roots modulo an unknown divisor, May](https://www.cits.ruhr-uni-bochum.de/imperia/md/content/may/paper/intro_to_coppersmiths_method.pdf)

## Absolute values suffice

The same error bound holds if the two observations per curve approximate only the magnitudes of its trace combination and that of its Jacobi-negative twist. Put $U=q a_p(E)$ and $V=p a_q(E)$. The two observed magnitudes approximate $|U+V|$ and $|U-V|$. Their half-sum and half absolute difference approximate the unordered pair $\{|U|,|V|\}$, because
$$
\frac{|U+V|+|U-V|}{2}=\max(|U|,|V|),\qquad
\frac{\big||U+V|-|U-V|\big|}{2}=\min(|U|,|V|).
$$
Both operations preserve the absolute error bound and rounding down preserves its integer version. For each curve try either entry, giving at most $2^k$ candidate lists. One list consists of noisy multiples $q|a_p(E_i)|$ on all $k$ curves. The absolute traces remain independent, with each atom at most twice the earlier bound. Every subsequent step of the proof applies. Trying all lists costs polynomial time for **fixed** $k$. These observations require no choices of hidden local signs.

## Allowing the number of curves to grow

Both the number of queries and the decoding time can remain polynomial in the input bit length while the error exponent approaches $1/2$. Write $L=\log N$ using natural logarithms and take the integer part of the following error budget:
$$
B=\sqrt N\,\exp(-4L/k).
$$
For unsigned estimates take $k=\lceil\log L\rceil$. For signed estimates one can take $k=\lfloor\sqrt L\rfloor$ because there are only two branches to try. These are asymptotic guarantees, with no claim about their constants on small inputs.

Here are the dimension-dependent bounds. The class-number argument above gives $\sup_t\Pr(a_i=t)\le L^C/H$ for an absolute $C$. Indeed, the conductor correction to an order class number is bounded by $\prod_{\ell\mid f}(1+1/\ell)\le\sum_{d\mid f}1/d\le1+\log f$, apart from the conductor factor already present in $\sqrt{|D|}$. Summing class numbers over the square divisors costs another harmonic sum. Increase $C$ to cover absolute traces. Put $D_0=L^{C+3}$. With probability tending to one the pivot has $|a_1|\ge H/D_0$ and the common gcd is less than $D_0$. For the pivot, the probability even one specified trace lies within $2H/D_0$ of zero tends to zero. For the gcd, sum $(O(L^C)/d)^k$ over $D_0\le d\le H$.

The first lattice now incurs a length loss of at most $K=k2^k$ times $O(HB)$ by classical LLL. Thus $t$ and the $b_i$ have size $O(KH)$ and the determinant bound becomes $W=O(KHB/q)$. The inequality $q/B\gg K D_0$ keeps the pivot large enough for the same argument. Unioning over the pivot and $t$ bounds the probability of a spurious direction by
$$
O(kKH)\big(O(KD_0L^C B/q)\big)^{k-1}.
$$
Its logarithm is at most $L/4+(\log 2)k^2+O(k\log L)-4L(k-1)/k$, tending to minus infinity for both choices of $k$. The primitive pivot size is at least $H/D_0^2$. The resulting small-root radius is at most $O(N^{1/4}D_0^2\exp(-4L/k))+2$, below the public cutoff $N^{1/4-1/(8(k-1))}$. At $m=2k+3$ the determinant bound in the next section leaves a margin of order $L$ in the logarithm, enough for the LLL loss of order $k$. Both lattices have dimension $O(k)$ and polynomial bit length. Integer polynomial root finding is polynomial time as well. In the unsigned case $2^k=O(L^{\log 2})$, so trying every assignment still costs polynomial time in $\log N$.

## Checks and scope

The experiment samples balanced semiprimes and random elliptic curves, evaluates their local traces with PARI using known factors, and adds independent bounded integer noise. It feeds the same noise to a signed experiment and to a separate experiment starting with just the magnitudes. Only the observations, the public modulus and the error bound reach the decoder. The decoder implements both lattice steps and integer root finding with python-flint. A reproducible run gave 32/32 verified splits for both signed and unsigned data at $k=3$, radius $\lfloor N^{1/3}\rfloor$, and 32/32 for each at $k=4$, radius $\lfloor N^{3/8}\rfloor$. The maximum injected noise exceeded $N^{1/4}$ for every input. Run `python check_joint_trace_precision.py --trials 32` with python-flint installed and `gp` on PATH. [Runnable check](check_joint_trace_precision.py)

The final lattice uses $N^{m-i}(Y+x)^i$ for $0\le i<m$ and $x^j(Y+x)^m$ for $0\le j<m$, scaling the degree-$j$ coefficient by the public root radius $R^j$. At the true root all basis polynomials are divisible by $q^m$. The determinant is $N^{m(m+1)/2}R^{m(2m-1)}$. For $R\le N^{1/4-1/(8(k-1))}$ and $m=2k+3$, the LLL length bound times $\sqrt{2m}$ is less than $N^{m/2}\le q^m$ for sufficiently large $N$. Consequently the first polynomial has the true integer root. Smaller $m$ are tried first, and each candidate factor is verified by gcd.

This relaxation needs reasonably accurate estimates on independently sampled curves. A method limited to a fixed CM curve and its twists cannot assume independent trace magnitudes. An estimator whose outputs have only a small bias in their signs does not supply the required numerical error guarantee.
