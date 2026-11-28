# How much can Jacobi weights amplify on a Fourier path?

The [multiplicity note](rh-multiplicity-transfer.md) evaluated the path with constant weights. Here the weight at each vertex can be any bounded function of its Jacobi symbol, chosen separately at every vertex. On a squarefree semiprime, an explicit three-dimensional calculation from the input predicts the normalized sum with error at most $2(p+q-2)/(pq-1)$, uniformly in path length. A single mask attains this error up to a factor $1-1/N$. The same construction applies on the prime-padded moduli used by the [current factoring reduction](padded-quarter-factor-periods.md).

One public translation or modulation between two such paths still admits a coarse classical evaluation. When the translation and modulation are both units, the entire normalized answer is $O(1/\sqrt N)$. The relevant prime-field character sum already appears in Benedetto, Benedetto and Woodworth, Theorem 3.4 and Lemma 3.6. The results below concern these normalized matrix elements and their precision. [Prime-field antecedent](https://rlbenedetto.people.amherst.edu/papers/BBW.pdf#page=6)

## A uniform bound for all centered paths

Let $M>1$ be odd and squarefree, with known Möbius sign $\mu$ (in particular $+1$ for $pq$ and $-1$ for $pq\ell$). Use counting-measure inner products, the unit vector $s(x)=1/\sqrt M$, $d=\mathbf1_{x=0}$, and the quadratic character $\chi(x)=(x/M)$, extended by zero on nonunits. The operators are

$$
(F_h f)(y)=\frac1{\sqrt M}\sum_{x\bmod M}e^{2\pi i hxy/M}f(x),\qquad
(D_f v)(x)=f(\chi(x))v(x),\quad |f(-1)|,|f(0)|,|f(1)|\le1.
$$

Every $h$ is a unit. A nonzero nonunit edge coefficient exhibits a divisor by gcd. A word $T$ is any product of these contractions. Our reading is $A=\langle s,Ts\rangle$. For a path on $k$ weighted vertices with $k-1$ Fourier edges this divides the literal sum by $M^{(k+1)/2}$. Complex phases, unequal edge coefficients and projectors are allowed.

Set $u=\chi^2s$, $v=\chi s$, $c=F_1u$, $t=\varphi(M)/M$, $a=\mu/\sqrt M$ and $b=\sqrt{1-a^2}$. Here $c(x)=c_M(x)/M$ for the Ramanujan sum $c_M$. On units $c=a u$. The Gauss identity gives $F_hv=\epsilon_M\chi(h)v$, with $\epsilon_M=1$ for $M=1\bmod 4$ and $i$ otherwise. Also $F_h$ exchanges $s,d$ and $u,c$ by orthogonality, scaling invariance and evenness. These formulas use the primitivity of $\chi$ at squarefree $M$. [Tóth–Haukkanen on Ramanujan transforms](https://arxiv.org/abs/1009.5281) · [Quadratic characters and the Fourier transform, van Dam–Hallgren–Ip](https://www.cse.psu.edu/~sjh26/shift.pdf)

The following vectors form an orthonormal basis for a three-dimensional invariant space $L$:
$$
U=u/\sqrt t,\qquad W=(c-au)/(b\sqrt t),\qquad V=v/\sqrt t.
$$
Indeed $\|u\|^2=\|c\|^2=\|v\|^2=t$, $\langle u,c\rangle=at$, and $v$ is orthogonal to $u,c$. The vector $W$ is supported on nonunits. In this ordered basis $F_h$ acts on $U,W$ by the first matrix below and scales $V$ by $\epsilon_M\chi(h)$. The mask acts on $U,V$ by the second matrix and scales $W$ by $f(0)$:
$$
\begin{pmatrix}a&b\\ b&-a\end{pmatrix},\qquad
\begin{pmatrix}m&n\\ n&m\end{pmatrix},\qquad
m=(f(1)+f(-1))/2,\quad n=(f(1)-f(-1))/2.
$$
The adjoints preserve $L$ as well. Thus $L$ and its orthogonal complement evolve separately. The projection of $s$ onto $L$ is $(u-ac)/b^2$. Its squared norm is
$$
\alpha=t/b^2=\frac{\varphi(M)}{M-1},
$$
and its unit direction has public coordinates $g=(b,-a,0)$. Let $T_L$ be the public matrix product and $G=\langle g,T_Lg\rangle$. The orthogonal-complement contribution to $A$ has absolute value at most $1-\alpha$. Since $|G|\le1$,
$$
|A-G|\le 2(1-\alpha).
$$
All constants are independent of the number of factors in the word. At $M=N=pq$ the right side is $2(p+q-2)/(N-1)$. For the single mask $f(1)=f(-1)=1$, $f(0)=-1$, the exact reading is $2t-1$, the public prediction is $1-2/M$, and the absolute gap is $2(1-1/M)(1-\alpha)$. Thus the scale is attained. The mask $f(z)=z^2$ instead gives $A=\varphi(N)/N$ exactly. Rounding $NA$ within $1/2$ would recover $p+q=N+1-NA$ and both factors.

### Exact dependence and numerical cost

Every state $Ts$ has public coefficients in the five columns $(s,d,u,v,c)$. To see the size of those coefficients, let $z=(z_U,z_W,z_V)=T_Lg$, let $z_0$ be the product of the values $f(0)$, and let $j$ be the number of Fourier operations. Then
$$
Ts=\frac{z_U u+z_Vv}{b}+\frac{z_W(c-au)}{b^2}
     +z_0 F_1^j\left(s-\frac{u-ac}{b^2}\right).
$$
For the last term, the two vectors $s-P_Ls$ and $d-P_Ld$ vanish on units. Every mask on their span is scalar $f(0)$ and each $F_h$ interchanges them. This proves the formula. Taking the inner product with $s$ gives the row $(1,1/\sqrt M,t,0,0)$, so the exact answer is affine in $t$ with public coefficients. Evaluating the state at a specified unit also uses only public values. For $M\ge15$ the five coefficients have total absolute value below 6, by $2/b+1+2(1+|a|)/b^2<6$ and $\|z\|\le1$.

For an explicit word of length $k$ with rational complex mask values, the public matrices require polynomial bit time in the input size and $\log(1/\eta)$ for numerical error $\eta$. Each exact factor has norm at most one. Approximating each factor and each multiplication to $O(\eta/(k+1))$ suffices by telescoping with a constant guard factor. An identical block supplied with a binary repetition count $K$ can also be powered by repeated squaring. With $O(\log K+\log(k+1)+\log(1/\eta))$ fractional bits beyond a constant for a block of length $k$, the propagated error is $O(\eta)$ since each squaring at most doubles a small error to first order. Square roots and Jacobi symbols are computable to the indicated cost. This accelerates the public prediction even for a succinctly specified repetition. Recovering the small difference $A-G$ requires a separate evaluator.

## One displacement between centered paths on a semiprime

Write $T_r f(x)=f(x-r)$ and $M_h f(x)=e^{2\pi i hx/N}f(x)$ in this section. Take $X,Y$ to be any two states prepared from $s$ by centered words. The reading is $\langle X,M_hT_rY\rangle$. This allows arbitrary centered paths on either side because adjoint gates are allowed. Check $\gcd(r,N)$ and $\gcd(h,N)$ first. Each coordinate is then zero, a unit, or already supplies a factor.

**Pure translation.** In the five columns above the matrix of inner products $\langle B_i,T_r B_j\rangle$ for unit $r$ is as follows. Write $a=1/\sqrt N$, $t=\varphi(N)/N$ and $s_\pm=\chi(\pm r)$.
$$
\begin{pmatrix}
1&a&t&0&0\\
a&0&a&a s_-&a^2\\
t&a&2t-1+2/N&s_-/N&a/N\\
0&a s_+&s_+/N&1/N&a s_+\\
0&a^2&a/N&a s_-&1/N
\end{pmatrix}.
$$
For example, two unit masks overlap on $(p-2)(q-2)$ residues. Over a prime $l$, deleting $x=0$ in $\sum_x\chi_l(x-r)$ leaves $-\chi_l(-r)$, and $c_l(x)=l\mathbf1_{x=0}-1$. The quadratic correlation $\sum_x\chi_l(x)\chi_l(x-r)=-1$ follows by counting the points $y^2=x(x-r)$ through the factorization $(2x-r-2y)(2x-r+2y)=r^2$. Multiplying the local sums gives the displayed matrix. Alternatively the last diagonal entry follows from Fourier orthogonality. A pure modulation reduces to this matrix by $M_h=F_1T_h F_1^{-1}$. Replacing $t$ by 1 changes any such reading by at most $72(1-t)$, using the coefficient bound of 6 at both ends and the largest entrywise derivative of 2. Identity displacement is covered by the centered theorem.

**Translation and modulation both units.** At each prime $l\mid N$ consider the space with orthonormal basis $d_l$, $\mathbf1_{x\ne0}/\sqrt{l-1}$, $\chi_l/\sqrt{l-1}$. Under CRT, centered words stay inside the tensor product of the two spaces. The local Fourier transforms preserve these spaces. Each global mask is a linear combination of $1,\chi,\chi^2$, which act as products of local masks. CRT changes the modulation parameter by a unit in each component.

The compression of a displacement with both local parameters nonzero to the local three-dimensional space has every entry at most $2\sqrt l/(l-1)$ in absolute value. The delta-to-delta entry vanishes. The entries with one delta have size at most $1/\sqrt{l-1}$. Two unit masks leave at most two deleted phases divided by $l-1$. A mixed unit and character pair leaves a Gauss sum and one deleted term divided by $l-1$. For the two characters the numerator is the quadratic ambiguity sum, bounded by $2\sqrt l$ by Benedetto–Benedetto–Woodworth's Theorem 3.4. They identify it up to phase with a Kloosterman sum. Hence the local operator norm is at most $6\sqrt l/(l-1)\le9/\sqrt l$. The tensor product gives
$$
|\langle X,M_hT_rY\rangle|\le \min(1,81/\sqrt N).
$$
This step is a consequence of an existing prime-field bound and CRT. [Theorem 3.4 and Lemma 3.6](https://rlbenedetto.people.amherst.edu/papers/BBW.pdf#page=6)

For target additive error $\varepsilon$, these formulas give an unconditional classical evaluator on the zero/unit cases in time polynomial in the word input size and $1/\varepsilon$. Reserve half the error for rounding. For an axis, trial-divide through $\lceil 288/\varepsilon\rceil$. A factor gives $t$ exactly, and otherwise $1-t\le1/p+1/q$ makes the substitution accurate enough. For a transverse displacement return zero if $81/\sqrt N\le\varepsilon/2$ and evaluate the defining finite transforms directly otherwise, since then $N\le (162/\varepsilon)^2$. The zero-displacement case obeys the same trial-division cutoff. Inverse-polynomial accuracy in the bit length is therefore available without supplied factors. The tests implement the public block and exact small reference calculations in double precision.

## Several shifted masks and a public permutation

There is also a positive evaluation result outside the single-displacement case. Between two centered preparations insert any operator $BY(x)=w(x)Y(\pi(x))$, where $|w|\le1$ and the weight, permutation and inverse permutation can be evaluated in polynomial bit time. A sequence of shifts, phase multipliers, and diagonal masks of shifted Jacobi symbols composes to this form. The weight can use information beyond Jacobi symbols. The next formula gives a classical additive estimator and identifies the four bulk averages it needs. Van den Nest's Theorem 3 gives a general sparse-operator simulation principle for states one can already sample and evaluate. Here the arithmetic step is obtaining usable amplitudes on an unfactored modulus. [Van den Nest, Theorem 3](https://www.rintonpress.com/xxqic11/qic-11-910/0784-0812.pdf)

Replace $u$ by $s$ and $c$ by $d$ in each state's five public coefficients. Both replacements have norm error $\sqrt{1-t}$ since $F_1(u-s)=c-d$. The resulting approximations have the forms
$$
\widetilde X(x)=\frac{A+B\chi(x)}{\sqrt N}+H\mathbf1_{x=0},
\qquad
\widetilde Y(x)=\frac{C+D\chi(x)}{\sqrt N}+J\mathbf1_{x=0}.
$$
For either state the error is at most $E=6\sqrt{1-t}$. Since the exact states and operator have norm at most 1, the change in the reading is at most $2E+E^2$, independent of either path length. The bulk contribution is
$$
\mathbb E_{x\bmod N}\big[\overline{A+B\chi(x)}\,w(x)(C+D\chi(\pi(x)))\big].
$$
The four averages are those of $w(x)$ times $1$, $\chi(x)$, $\chi(\pi(x))$ and $\chi(x)\chi(\pi(x))$. The two terms with one point mass are evaluated at $x=0$ and $x=\pi^{-1}(0)$ with the indicated $1/\sqrt N$ normalization. Add $\bar H Jw(0)$ if these points coincide. The integrand has magnitude at most 36 by the coefficient bound. Independent uniform samples estimate the real and imaginary parts to accuracy $\eta$ with $O(\eta^{-2}\log(2/\delta))$ evaluations and failure probability at most $\delta$.

For requested $0<\varepsilon\le1$, trial-divide through $\lceil 3200/\varepsilon^2\rceil$. If this finds no factor then $1-t\le2/p$ for $p$ the smaller prime, so $E\le0.15\varepsilon$ and the replacement costs less than $\varepsilon/2$. Use the rest of the budget for sampling and rounding. This yields a value or a divisor in randomized polynomial time in the input size, $1/\varepsilon$ and $\log(2/\delta)$.

An estimator can also return a value when trial division succeeds. With the factors, all five columns are pointwise computable. Independently of the state coefficients, sample from the equal mixture of the five normalized squared-column distributions and their pullbacks under $\pi$. For $s,d,u,v$ these distributions are uniform residues, a point mass, or uniform units. For $c$ the distribution factors under CRT. At a prime $l$ select zero with probability $(l-1)/l$ and otherwise a uniformly random nonzero residue. The mixture density $P(x)$ is public given the factors. Each $|B_i(x)|$ and $|B_i(\pi(x))|$ is bounded by $\sqrt{10P(x)}$, since all five column norms are at most 1. The unbiased summand $\overline{X(x)}w(x)Y(\pi(x))/P(x)$ therefore has magnitude at most 360.

This gives four specific classical scores for a proposed middle permutation and weight. It takes a separate argument to show that any one correlates with the parity residual. A dense Fourier operation inside that middle sequence can invalidate the permutation formula. For the finite check I used inversion on units, the identity on nonunits, and an additive shift, with a shifted Jacobi phase. Computing its four averages over every residue checked the expansion and its systematic error separately from sampling noise.

## Consequence for the active prime-padding question

On $M=N\ell$ with $N<\ell<2N$ prime, the centered residual obeys
$$
|A-G|\le2(1/p+1/q+1/\ell).
$$
A bounded target such as the parity residual $Y_{\rm even}-d/N$ therefore has almost the same correlation with the real part of $G$ as with the real part of $A$. If the full path has inverse-polynomial correlation on balanced semiprimes, its public three-dimensional part must already have it. This gives a direct test for any proposed public mask rule.

There is a narrower case where the existing prime calibration settles the public part as well. Fix $p<q\le2p$ and let the mask values and the sequence of gate types and Jacobi phases depend on the padding prime only through its residue modulo $e\le(\log N)^C$ coprime to $N$. Permit the public coefficients to depend on $N$ and take at most $(\log N)^C$ gates. For example, fixed nonzero integer edge labels coprime to $N$ meet the phase condition if $e$ includes 4 and their quadratic character conductors, and this joint modulus meets the size bound. Set $a=0,b=1$ in the public matrices and initial unit vector, keeping the phases. Telescoping costs $O((k+1)/\sqrt{N\ell})$ in the normalized reading. The resulting bounded score depends only on the allowed residue. The branch's small-residue calibration then gives $|\mathbb E_\ell[(H-B)\Re A]|=O_C(N^{-c})$ for some $c>0$, with $H,B$ the corrected sign and public triangle of that result. The same holds for the imaginary part. Arbitrary rapidly varying mask rules are outside that last correlation estimate. [Calibration theorem and definitions](padded-quarter-prime-calibration.md#which-public-scores-it-calibrates) · [Public-score factoring criterion](padded-quarter-factor-periods.md#a-public-score-can-supply-the-signal) · [Fouvry–Shparlinski's prime-sum input](https://www.impan.pl/shop/publication/transaction/download/product/82801)

## Prior work and reopening condition

The repository already treats [Weil representation traces](../../notes/conn_alg.md), [Fourier mass on nonunits](nonunit-fourier-sampling.md), [Jacobi features on padding primes](padded-jacobi-prime-test.md), and [long runs of translated unit masks](quadratic-chirp.md#deterministic-queries-using-schemmel-totients). The latter is the Schemmel totient or an interval-factorial zero test. The quantum Jacobi factoring circuit exploits unequal prime exponents. Both exponents in the semiprime here are one. I found the local Fourier identities and prime ambiguity bounds in prior work. The searches returned no exact match for the uniform-in-length semiprime projection estimate or its padded-prime corollary. Priority remains unverified. [Kahanamoku-Meyer et al.](https://arxiv.org/abs/2412.12558) · [Benedetto et al.](https://arxiv.org/abs/1107.1887)

Two displacements separated by a new operator can leave the invariant space and later return to it. Even two opposite displacements with identity between them return the initial vector exactly. A candidate beyond this calculation needs to identify which part of such a return depends on the hidden primes, how to evaluate it classically from $N$, and whether its correlation clears the padded-prime decoder's threshold. A large amplitude from canceling two known displacements gives a public constant.

The [reproducible check](check_jacobi_fourier_paths.py) compared 448 centered words on eight semiprimes, 448 axis readings, 224 transverse readings, 48 weighted permutations, and 72 centered words on three padded moduli with direct finite transforms. It also checked all 11,456 displacements with nonzero coordinates for eight small prime fields, up to 101, and the one-mask sharpness example on all eight semiprimes. The largest semiprime in the full-array check was $97\cdot103$. The bounds above follow from the calculations for arbitrary allowed inputs.

```sh
OPENBLAS_NUM_THREADS=1 python experiments/polylog_factoring_2026_11_27/check_jacobi_fourier_paths.py
```
