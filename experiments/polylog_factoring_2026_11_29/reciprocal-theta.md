# A reciprocal theta formula and a computable group of Fourier nodes

Let $K_n=K_{n,1}$ be the monic folded integer theta polynomial, $e(t)=\exp(2\pi i t)$, and $e_n(x)=e(x/n)$. Every sample $K_n(-e_n(v))$ is given by the same continuous function of a modular inverse, with a scale fixed by $\gcd(v,n)$. This identifies groups of related nodes that admit a direct evaluation. The corresponding outer Fourier coefficients are positive and encode distances to modular square roots. [Polynomial definition](winding-square-prefix.md) · [Factoring reductions and remaining precision gap](positive-theta-factoring.md)

## The reciprocal formula at every node

Use the odd part of the quadratic Fourier series associated with Riemann's nondifferentiable function,
\[
R_k(t)=\sum_{\substack{j\in\mathbb Z\\j\ {\rm odd}}}\frac{e(j^2t)}{|j|^{2k}},\qquad W(t)=\frac4{\pi^2}R_1(t).
\]
In particular $W(0)=1$. For $d=\gcd(v,n)$, $m=n/d>1$, $u=v/d$ and $\varepsilon_m=1$ or $i$ according as $m=1$ or $3\bmod4$,
\[
1+\frac{2}{n}K_n(-e_n(v))
 =\frac{\sqrt m}{d}\,\varepsilon_m\left(\frac{u}{m}\right)
 W\left(-\frac{[\, (16u)^{-1}\,]_m}{m}\right).
\]
For $m=1$ the right side is $1/d$. Thus on units the normalized theta samples, after the public phase correction and inversion, are exactly the values of $W$ on the unit grid. The loss at a nonprimitive node is $d^{-3/2}$ relative to the unit scale. The first two terms $j=\pm1$ of $W$ have combined absolute weight $8/\pi^2$. The others have total weight $1-8/\pi^2$. Consequently $16/\pi^2-1\le |W(t)|\le1$ uniformly, even at irrational arguments.

To prove the identity let $f(t)=1-4\|t\|$ and $k_s=[X^s]K_n$. Orienting each pair of opposite square roots by its even representative gives
\[
\frac{(-1)^s k_s}{n}=\frac12\left(\sum_{4y^2=s\bmod n} f(y/n)-\mathbf1_{s=0}\right).
\]
The correction removes the unpaired $x=0$ excluded from the polynomial. Fourier transformation in $s$ gives $\sum_y f(y/n)e_n(4vy^2)$ on the left after the normalization above. The circle coefficients of $f$ are $4/(\pi^2 j^2)$ at odd $j$ and zero otherwise. Averaging over the $d$ lifts of a residue modulo $m$ retains only multiples of $d$, hence the sum of the $d$ weights is $f(y/m)/d$. Finally expand $f$ at modulus $m$ and complete the square in the primitive quadratic Gauss sum. This gives the displayed formula without knowing the factors. The quadratic series and its behavior at rational points are classical. The input-specific identity here is the orientation and exact normalization for the folded polynomial. [Earlier orientation](fixed-square-coefficient.md) · [Broucke and Vindas, Gauss sums for Riemann’s function](https://doi.org/10.4171/jfg/137)

For example the full unweighted mean of $W(j/n)$ is $1/L^2$, where $L=\prod_{p^a\parallel n}p^{\lceil a/2\rceil}$. Only integer frequencies divisible by $L$ survive. The mean over units is $\lambda(n)/n$ with $\lambda(n)=(-1)^{\Omega(n)}$. Indeed the local unit average is $c_{p^a}(j^2)/\varphi(p^a)$. Under the normalized odd weights $4/(\pi^2j^2)$, divisibility by an odd integer $D$ has probability $D^{-2}$, independently across coprime divisors. For $a$ even the local mean is $p^{-a}$. For $a=2l+1$ it is $p^{-2l-2}-(p^{-2l}-p^{-2l-2})/(p-1)=-p^{-a}$. These particular complete means contain little information on a squarefree semiprime.

## Summing a group without iterating over its nodes

For any odd $D$, rational $t$, and index $s$, orthogonality gives
\[
\frac1D\sum_{j=0}^{D-1}e_D(-sj)R_k(t+j/D)
 =\sum_{\substack{\ell\ {\rm odd}\\\ell^2=s\bmod D}}\frac{e(\ell^2t)}{|\ell|^{2k}} .
\]
Suppose the applicable odd residue classes modulo $2D$ are listed. A factored $D$ and a unit square witness give these classes by CRT, in time proportional to $2^{\omega(D)}$ up to polynomial factors. With $H$ classes supplied, the grouped sum has a classical absolute-error $2^{-p}$ algorithm at cost $H\operatorname{poly}(p,k,\log D,\operatorname{bits}(t))$. This gives polynomial cost in the input bit length for bounded $\omega(D)$, including a single arbitrarily large known prime power. The group is in the reciprocal coordinate of the theta formula. The series also defines its values at the nonunit grid points.

One bit-complexity proof truncates $|\ell|$ above $2^{p+4}$. The absolute tail is at most $2/2^{p+4}$ for every $k\ge1$. On each positive dyadic interval expand $\ell^{-2k}=c^{-2k}(1+z)^{-2k}$ about its midpoint $c$, so $|z|\le1/3$. Cauchy's bound on $|z|=2/3$ gives Taylor remainder at most $2\cdot3^{2k}2^{-J}$ after degree $J$. Taking $J=O(p+k+1)$ pays for even the full number of integers in the truncation. Parametrizing each class by an arithmetic progression leaves normalized polynomial weights times a quadratic phase. Hiary's Theorem 1.1 gives polynomial bit cost in the degree, log of the progression length and requested precision. The affine substitution in the polynomial requires only polynomially many guard bits. Negative terms are handled by reflection. [Hiary, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n2-p03-p.pdf)

The implemented evaluator uses a Gaussian integral with interval arithmetic. Let $\Theta(x)=\sum_{\ell\ {\rm in\ classes}}e(\ell^2t)e^{-x\ell^2}$. The desired sum is
\[
\frac1{\Gamma(k)}\int_{\mathbb R} e^{ky}\Theta(e^y)\,dy .
\]
On either line $\Im y=\pm\pi/4$, the integrated absolute value is at most $4\cdot2^{k/2}$, by summing the integrals of the absolute terms. On the real line $\sum_{\ell\ne0}e^{-x\ell^2}\le\sqrt{\pi/x}$, and for $x\ge1$ it is at most $3e^{-x}$. The real-line trapezoidal estimate on the strip therefore gives discretization error at most $8\cdot2^{k/2}/(\exp(\pi^2/(2h))-1)$ for step $h$. This also follows by Poisson summation and moving the contour for each nonzero Fourier mode. The code uses $h^{-1}=\lfloor(p+k+17)/6\rfloor$. It cuts the left tail at $-\lceil2(p+12)/(2k-1)\rceil$ and the right tail at $2\operatorname{bitlength}(p+k+16)+3$. The left tail of the discrete sum is bounded by $4\exp(-(p+12))$. On the right $e^y/2\ge (k+1)y+p+10$, bounding the omitted terms by a geometric tail. Each of these three errors is below $2^{-p-6}$. [Trapezoidal strip estimate, Trefethen and Weideman, Theorem 5.1](https://people.maths.ox.ac.uk/trefethen/sirev56-3_385.pdf)

For one centered class $r\bmod l$, $l=2D$, the Gaussian value is
\[
 e(r^2t)e^{-xr^2}\theta_3\left(2trl+i xrl/\pi,\;2tl^2+i xl^2/\pi\right).
\]
The real phases can be reduced by exact integer arithmetic. For $xl^2<1$ the code evaluates this theta function with FLINT's complex ball arithmetic. For $xl^2\ge1$ it sums the few Gaussian terms whose magnitudes exceed its tail budget, with a geometric bound for the rest. The accumulated enclosure includes the three external errors above. The implementation checks the final radii before returning. [Johansson on rigorous numerical theta evaluation](https://arxiv.org/abs/1806.06725) · [Evaluator](riemann_group.py)

## What happens to translated samples of the original polynomial?

On a balanced squarefree $n=pq$ let $Y_s(v)=\operatorname{Re}(z^{-s}K_n(z))$ for $z=-e_n(v)$ and unit $s$. Consider any distinct offsets $t_1,\ldots,t_L$ with pairwise unit differences and real weights $w_j$ of sum one, chosen before a uniform random shift $v$. A nonzero nonunit difference already gives a divisor. For $L\le c\sqrt q$ with sufficiently small absolute $c$,
\[
\operatorname{Var}_v\left(\sum_j w_jY_s(v+t_j)\right)\gg n^3\sum_j w_j^2 .
\]
In particular independent uniform groups still need $\Omega(n)$ individual evaluations for root-mean-square error $n$. Allowing optimal importance sampling of the group offset still costs $\Omega(n/L)$ individual evaluations. This covers arbitrary polynomial-in-bit-length stencils. A method that computes a whole group without paying for each node has different costs. Randomly shifted quadrature and its Fourier variance formula have classical precedents. [Cranley and Patterson](https://doi.org/10.1137/0713071) · [Original single-node lower bound](two-prime-coefficient.md#independent-theta-node-sampling-has-high-variance)

Here are details of the lower bound. In the proof of the single-node bound, retain $r=4a^2$ for units $a$ with $\chi_p(2s-r)=-1$. The reflected coefficient vanishes, so the retained Fourier energy of a group is one quarter of $\sum_r k_r^2|\sum_j w_j e_n(t_j(r-s))|^2$ on this set. Its diagonal before the factor $1/4$ is $\gg n^3$. For an off-diagonal difference $d$, use $k_r^2=n^2 F(a)^2$, $F(a)=f(a/n)+f(ha/n)$, where $h$ is a mixed root of one, and divide out the four copies. The discrete Fourier coefficients of $F^2$ have absolute sum at most four. Before removing nonunits, the other factor is $e_n(4d a^2)$ times an indicator depending only on $a\bmod p$. Each of its normalized Fourier coefficients is $O(1/\sqrt q)$ by CRT and the primitive quadratic Gauss sum at $q$. Removing nonunits costs $O(1/p+1/q)$. Hence each off-diagonal is $O(n^3/\sqrt q)$. Since $(\sum |w_j|)^2\le L\sum w_j^2$, the diagonal dominates. Dividing the variance by the number of independent groups yields the uniform bound. For importance sampling, the reciprocal formula gives a group sup norm $O(n^{3/2}\sum|w_j|)$. The first absolute moment is at least its second moment divided by that sup norm. The best single-group importance second moment is at least the square of that first absolute moment, hence $\gg n^3/L^2$. Subtracting the squared mean costs at most $4n^2$.

## How much of the grid fits in a small linear representation?

There is a sharp distinction between coarse and fine absolute accuracy even for the scalar sequence $R_k(j/n)$. Form the Hermitian circulant with entries $R_k((i-j)/n)/n$. Its eigenvalues are
\[
A_s=\sum_{m\ {\rm odd},\ m^2=s\bmod n}|m|^{-2k}.
\]
For a squarefree semiprime $n=pq$, its exact rank and the least order of a complex constant-coefficient recurrence for the full sequence are both $(p+1)(q+1)/4$. Indeed each square residue has strictly positive weight, CRT counts all square residues including zero, and exponentials with distinct frequencies are linearly independent. Thus exact rank determines $p+q$. The archive had already examined the dimensions of the semiprime Weil representation; vector-valued Hecke theory supplies further algebraic structure. Here positivity makes the dimension visible in this particular scalar and gives an accuracy-dependent statement as well. [Archive Weil-representation audit](../../notes/conn_alg.md) · [Bruinier and Stein](https://www.mathematik.tu-darmstadt.de/media/algebra/homepages/bruinier/publikationen/weil5.pdf)

For $1\le X\le n$ the number of eigenvalues at least $X^{-2k}$ is $\Theta(X)$, uniformly in $k\ge1$ and in the two primes. Every odd $1\le m\le X$ supplies such an eigenvalue and at most four residue classes yield the same square. Conversely in each class modulo $2n$ its total mass is at most four times its nearest term. A square with no odd representative of absolute value at most $5X$ therefore has weight strictly below $16(5X)^{-2k}<X^{-2k}$. This proves both bounds. Retaining the squares supplied by small integer representatives gives the corresponding upper bound on numerical rank without factoring. For an explicit approximate circulant one can simply truncate the original series at $X$. Each of the at most four classes for any eigenvalue has omitted mass $O(X^{-2k})$ by spacing $2n$ and $X\le n$. This yields a rank-$O(X)$ matrix with operator error $O(X^{-2k})$.

At $k=1$ and absolute error below $n^{-2}$ this already requires linear rank. At high $k$ many bits of *absolute* accuracy are available with small rank. The reduction in the companion note asks for relative accuracy on selected small positive eigenvalues. This argument excludes uniform low-rank operator compression at the specified fine scale. It permits fast implicit computations at a specified index.

## Verification

The checker compared 1,155 original theta values against the reciprocal formula, covering every gcd stratum on the odd moduli through 67. Five grouped evaluations overlapped independent periodic Hurwitz-zeta enclosures. Small groups also agreed with literal averaging of the shifted series. The largest check used $D=3^{29}5^{18}7^{12}$, which has 122 bits. It requested 268-bit absolute accuracy, used eight explicit classes, and agreed with a separate 384-bit calculation. Eight covariance checks used exact folded coefficients and numerical Fourier transforms. Forty-five numerical-rank checks compared the scale bounds with independent Hurwitz-zeta weights. The group verification supplies precisely the classes needed for filtering. [Checker](check_reciprocal_theta.py)
