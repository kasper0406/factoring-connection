# Off-grid Jacobi readings as probes of a cyclotomic denominator

The fixed-width polynomial $\Phi_N$ has poles in its quotient formula at the separate prime lattices, canceled by the numerator. Away from those points the unknown squared denominator is
$$
 D(\theta)=(2-2\cos(2\pi p\theta))(2-2\cos(2\pi q\theta)).
$$
Its Fourier coefficients at $\pm p,\pm q$ have magnitude two. A natural public probe is the normalized generalized Fekete polynomial
$$
 J(\theta)=N^{-1/2}\sum_{x=0}^{N-1}\chi_N(x)e^{2\pi ix\theta},\qquad \chi_N(x)=\left(\frac{x}{N}\right).
$$
Here $N=pq$ for distinct odd primes. The probe vanishes on the nonprimitive $N$th roots, and a classical algorithm estimates it between roots using the unfactored input. Fixed-degree polynomial combinations of these readings have negligible correlation with the missing denominator on balanced inputs. [Companion concentration theorem](cyclotomic-energy-sampling.md)

## A factor-free off-grid evaluator

Write $e(t)=\exp(2\pi i t)$. On the $N$th roots the primitive quadratic Gauss formula gives $J(j/N)=\epsilon_N\chi_N(j)$ with $\epsilon_N=1$ or $i$ according as $N=1$ or $3\bmod 4$. For $|\delta|\le1/2$ ordinary interpolation gives
$$
 J((j+\delta)/N)=\epsilon_N\sum_s w_s(\delta)\chi_N(j+s),\qquad
 w_s(\delta)=\frac1N\sum_{x<N,\,x\ge0}e\big(x(\delta-s)/N\big)
$$
with $s$ ranging over centered residues. The geometric sum gives $|w_0|\le1$ and $|w_s|\le1/|s|$ otherwise, since $|\delta-s|_N\ge |s|-1/2$. Consequently $\sum|w_s|=O(\log N)$ uniformly in the offset. Interpolation and local character approximations also feature in the prime-conductor limit theorem of Klurman, Lamzouri and Munsch. The cyclotomic divisors of the corresponding generalized polynomials are studied by Mináč, Nguyen and Tân. [Prime-conductor precedent](https://arxiv.org/abs/2306.07156) · [Composite-conductor algebra](https://arxiv.org/abs/2206.11778)

Uniformly choose one of the $O(\log N)$ nonempty shells consisting of zero or $2^a\le |s|<2^{a+1}$, then choose $s$ uniformly within that shell. Divide $\epsilon_N w_s\chi_N(j+s)$ by its selection probability. The resulting sample is unbiased and has magnitude $O(\log N)$ because a shell of nonzero indices has at most $2^{a+1}$ entries. Hence $O(\varepsilon^{-2}\log^2 N\log(1/\eta))$ samples suffice for additive error $\varepsilon$ with failure probability $\eta$. Modular arithmetic, the Jacobi symbol and a geometric sum evaluate each term in bit time polynomial in the input precision, $\log N$ and $\log(1/\varepsilon)$. One can take $\delta=1/2$ throughout. The implementation uses bounded ratios when evaluating the weights. [Checker](check_cyclotomic_fekete.py)

## What fixed-degree postprocessing can recover

Consider a monomial of total degree $d\ge1$ in a fixed collection of $J((j+s+\delta)/N)$ and their conjugates, with shifts and offsets fixed independently of the running index $j$. Expand it by the interpolation formula. Its coefficient weights have total absolute sum at most $(C\log(2N))^d$ for an absolute $C$. Every term in the expansion is a product of $d$ Jacobi symbols of affine shifts of $j$. Repeated shifts are allowed.

For a nonzero frequency $h\bmod N$, at least one prime factor $r$ of $N$ sees a nontrivial additive character. At that prime, the summand is $\chi_r(P(j))$ times a nontrivial additive character, with $P$ a product of $d$ monic linear factors. If $P$ is a square modulo $r$, its quadratic character is one outside at most $d$ points. Its normalized nonzero Fourier coefficient is at most $d/r$. Otherwise the set of roots of odd multiplicity is nonempty. Suppose $d<r$. For every nonzero $t\bmod r$, that set cannot be invariant under translation by $t$, so $P(X+t)P(X)$ has a root of odd multiplicity. The ordinary Weil bound on its character sum gives normalized magnitude at most $2d/\sqrt r$. Squaring the twisted Fourier coefficient and averaging these autocorrelations over $t$ bounds its magnitude by $\sqrt{1/r+2d/\sqrt r}$. CRT factors the full sum and the other local mean has magnitude at most one. This derivation uses only the ordinary multiplicative-character bound. [Weil bound and its squarefree-modulus use in Chang, §1](https://math.ucr.edu/~mcc/paper/Char060113.pdf#page=6)

Thus for fixed $d<p$ every nonconstant Fourier coefficient of this monomial has magnitude at most
$$
 (C\log(2N))^d\left(d/p+\sqrt{1/p+2d/\sqrt p}\right).
$$
A polynomial combination scales this bound by its coefficient absolute sum, using the largest degree and $C\log(2N)\ge1$. For balanced inputs and fixed degree it tends to zero faster than any inverse power of $\log N$, even if that absolute sum grows polynomially in $\log N$. This excludes inverse-polynomial correlation with $D-4$, which has just eight nonconstant Fourier terms counted with signs of the frequencies. It also excludes a small mean absolute error for approximating $D$, because such an error would bound the error at each of its Fourier coefficients. The statement permits shifts depending on $N$, but an explicit weight depending on $j$ is outside this class.

For a bounded Lipschitz function $g$ of one reading there is a separate constant-accuracy obstruction. Truncate the interpolant to $|s|\le K$. Its mean square tail over $j$ is at most $\sum_{|s|>K}|w_s|^2\le2/K$ by Parseval and the Gauss bound $|\widehat\chi_N(h)|\le1/\sqrt N$ in normalized Fourier convention. The mean error in $g$ is therefore at most $\operatorname{Lip}(g)\sqrt{2/K}$. For $|g|\le1$ its action on the truncated sum is a function of $m=2K+1$ local signs. Restrict to the sign cube and expand in Walsh monomials. Their coefficients have absolute sum at most $2^{m/2}$ by Parseval. The multilinear extension remains bounded by one when a sign is zero, since it averages over the missing signs. The difference on zeros therefore costs at most $2m(1/p+1/q)$ in mean. Apply the preceding prime-field estimate directly to each Walsh monomial, with degree at most $m$ and no interpolation weights. Taking $K=\lfloor(\log_2 p)/8\rfloor$ proves that all nonzero Fourier coefficients of $g(J)$ tend to zero as $p\to\infty$, uniformly in $\delta$, for a fixed Lipschitz bound. This last argument excludes constant correlation and allows smaller advantages outside its error bound.

## The squared magnitude and direct checks

For the specific probe $|J|^2$, the correlation estimate is sharper. Its ordinary Fourier coefficient at $0<m<N$ is the sum of $\chi_N(x)\chi_N(x+m)/N$ over $0\le x<N-m$. Completing to the full circle costs at most $m/N$. The complete sum factors into local correlations, $-1$ at primes not dividing $m$ and $r-1$ at a prime $r\mid m$, before division by $N$. This follows by counting the solutions to $y^2=x(x+m)$ when $m\ne0\bmod r$. On a shifted grid the other frequency representative contributes at most another $m/N$. At $m=p,q,p+q,q-p$ the total bound is $5/p$, and the nonconstant coefficient absolute sum of $D$ is 12. Therefore
$$
 \left|\mathbb E_j |J((j+\delta)/N)|^2(D((j+\delta)/N)-4)\right|\le60/p .
$$
The same bound holds after averaging continuously in the angle. As an importance proposal proportional to $|J|^2$, its bounded density also fails the concentration test in the companion note.

Nine factor-free Monte Carlo evaluations at $\delta=1/2$ used 65,536 samples each on three small semiprimes. The maximum complex error against independent dense transforms was below $0.053$. The respective centered squared-magnitude correlations were $0.41958,\ 0.14996,\ 0.07958$ for $N=11\cdot13,31\cdot37,101\cdot107$. The asymptotic claims follow from the bounds above. [Reproduce the finite checks](check_cyclotomic_fekete.py)
