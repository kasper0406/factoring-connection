# Exact elliptic traces over an unfactored balanced semiprime

The existing evaluator takes a binary integer $N=pq$ with distinct primes $5\le p<q<2p$ and a smooth public curve $E$, and returns the residue $G=q a_p(E)+p a_q(E)\bmod N$. Its direct cost is $\widetilde O(N^{1/4})$ bit operations. I found a way to use a single unit-denominator hypergeometric series for the Legendre family, with the same exponent. I also found quantitative limits on three proposed shortcuts. In particular, every fixed linear combination of shifted quadratic characters that gives the exact local trace on all smooth Legendre curves needs at least $\lfloor(s-1)/4\rfloor+1$ terms at each hidden prime $s$. This rules out a short version of the usual point-count sum. Fast nonlinear computations of a trace remain open in the unfactored model. [Previous exact evaluator and randomized reduction](exceptional-elliptic-sum.md) · [Code and checks](exact_trace_legendre.py)

## A single public period computation for both hidden characteristics

Take the Legendre curve $E_\lambda:y^2=x(x-1)(x-\lambda)$ with $\gcd(\lambda(1-\lambda),N)=1$. Put $b=\lfloor(\sqrt{2N}-1)/2\rfloor$ and $m=2b+2$. The inequality $q<\sqrt{2N}<2p$ implies $(q-1)/2\le b\le p-1$ and $q<m\le 2p$. This public cutoff also handles $q=2p-1$. The preceding weighted block evaluator is valid at $m=2p$ because its denominators only reach $m-1$. Define

$$
F_b(x)=\sum_{j=0}^b\binom{2j}{j}^{\!2}(x/16)^j,\qquad
D_h(x)=\sum_{j=0}^h\binom hj^{\!2}x^j .
$$

For each $s\in\{p,q\}$, $h=(s-1)/2\le b<s$. Thus $\binom{-1/2}{j}^2\equiv\binom hj^2\bmod s$ throughout the publicly chosen window. Consequently $F_b(x)=D_h(x)$ in $\mathbf F_s[x]$. Coefficient extraction in $x^h(x-1)^h(x-\lambda)^h$ gives $a_s(E_\lambda)\equiv(-1)^hD_h(\lambda)\bmod s$. Changing $x$ to $1-x$ twists the curve by $-1$, so $D_h(1-\lambda)\equiv(-1)^hD_h(\lambda)$ on smooth parameters. Thus **$F_b(1-\lambda)$ returns the two unweighted traces simultaneously**. The prime-field Hasse polynomial and its hypergeometric representation are classical. Here the one cutoff determined by $N$ works at both hidden primes. [Adolphson–Sperber on the hypergeometric Hasse invariant](https://www.sciencedirect.com/science/article/pii/S0022314X14000961) · [El-Guindy–Ono, §1](https://uva.theopenscholar.com/files/ken-ono/files/129_8.pdf)

For **the exact requested $G$** the identity is

$$
G=(p+q)F_b(1-\lambda)\pmod N .
$$

The scalar $p+q$ has the public expression $1-(-1)^{m-1}\binom{N-1}{m-1}\bmod N$. In the signed product $\prod_{k=1}^{m-1}(1-N/k)$, reduction modulo $s\mid N$ kills $N/k$ everywhere except $k=s$, and every cancelled denominator is integral at $s$. The signed product is therefore $1-N/s\bmod s$. The older report already used this binomial for cofactor sums. Computing it exactly returns $p+q$ itself and hence suffices to split $N$ by a quadratic equation. This identity isolates the missing weight but supplies no improved running time for $G$. [Earlier signed-binomial cutoff](../polylog_factoring_2026_11_27/quadratic-chirp.md#a-single-signed-binomial-residue-per-cutoff-suffices)

For factoring there is a direct use of $F_b$ that avoids this missing weight. Pick a smooth $\lambda$ with $(\lambda/N)=-1$. Compute $U=F_b(\lambda)$ and $V=F_b(\lambda^{-1})$. Palindromicity gives $U=(\lambda/s)V\bmod s$. If both local Hasse invariants are nonzero, $\gcd(U+V,N)$ and $\gcd(U-V,N)$ are the two primes. If just one vanishes, $\gcd(U,N)$ gives the supersingular prime. Uniform public sampling has constant expected trial count. At least $(p-3)/2$ residues give a smooth ordinary curve at $p$ by the degree of $D_{(p-1)/2}$. For each such residue, at least $(q-3)/2$ smooth choices at $q$ give the opposite sign. This lower bounds the success probability by $(p-3)(q-3)/(4pq)$. For $N=1{,}338{,}943$, $b=817$, $\lambda=3$, the two public evaluations are 606443 and 143312. The two gcds recover 1327 and 1009.

Consecutive terms $u_j$ of $F_b$ satisfy $u_j/u_{j-1}=x(2j-1)^2/(4j^2)$ as a formal recurrence. Writing the update by cross multiplication avoids divisions by $u_j$. A triangular $2\times2$ numerator matrix advances the term and its prefix sum with common denominator $4j^2$. The denominator is a unit for every $j\le b$. The implementation composes square-root-length polynomial blocks and multipoint-evaluates at their starts **modulo $N$**. This gives $\widetilde O(\sqrt b)$ bit operations, the same $N^{1/4}$ exponent as the earlier four-dimensional evaluator modulo $N^2$. The smaller recurrence evaluates the unweighted pair on the Legendre family. [Bostan–Gaudry–Schost](https://specfun.inria.fr/bostan/publications/BoGaSc07.pdf)

## How many exponentiations or character samples can replace the period?

Fix either hidden prime $s$, $h=(s-1)/2$. Locally $G(E_\lambda)=cD_h(\lambda)$ for a nonzero scalar $c=(N/s)(-1)^h\bmod s$. Each smooth local $\lambda\in\mathbf F_s\setminus\{0,1\}$ extends to a smooth global parameter by CRT. The following bounds allow all weights and exponents to depend on $s,N$. Their independence of the queried curve parameter is the restriction.

**Unshifted powers of arbitrary exponent.** Suppose $G\bmod s=\sum_{i=1}^r c_i\lambda^{e_i}$ at every smooth parameter. Then $r\ge h-1=(s-3)/2$, even for arbitrarily large positive or negative exponents. Reduce the exponents modulo $s-1$. The resulting representative of degree at most $s-2$ agrees with $cD_h$ on every nonzero element except possibly 1. Their difference is a scalar multiple of $1+X+\cdots+X^{s-2}$, the polynomial vanishing at precisely those $s-2$ points. If that scalar is zero there are $h+1$ nonzero coefficients. Otherwise every coefficient from $h+1$ through $s-2$ is nonzero, accounting for $h-1$ terms. It follows that a small list of character powers with fixed coefficients cannot uniformly recover $G$. This is a statement about the multiplicative powers over the local field.

**Shifted quadratic-character samples.** Euler's criterion gives $\chi_s(a+b\lambda)=(a+b\lambda)^h$ in $\mathbf F_s$, including the value zero. A uniform identity

$$
 cD_h(X)=\sum_{k=1}^r u_k(a_k+b_kX)^h
$$

on the smooth inputs requires **$r\ge\lfloor h/2\rfloor+1$**. The ordinary affine point-count formula is itself a sum of this kind because $a_s(E_\lambda)=-\sum_x\chi_s(x(x-1))\chi_s(x-\lambda)$. Even optimally chosen sample points and weights require a linear number of local samples in this model. The proof holds for coefficients in the algebraic closure of $\mathbf F_s$. The constant $c$ has no effect on the rank.

To verify the bound, agreement on $s-2>h$ smooth inputs forces a polynomial identity. Set $t=\lfloor h/2\rfloor$. For a degree-at-most-$h$ polynomial with coefficients $f_k$, form the matrix $M_{ij}=f_{i+j}/\binom h{i+j}$, $0\le i,j\le t$. A single affine power has matrix equal to

$$
 a^{h-2t}\,v v^{\mathsf T},\qquad v_i=a^{t-i}b^i\quad(0\le i\le t),
$$

so its rank is at most one. For $D_h$ the matrix entries are $\binom h{i+j}$. To see that the matrix is invertible, multiply row $i$ by $(i+1)^{\overline t}/\binom hi$. The new column $j$ gives the evaluations at $i=0,\ldots,t$ of

$$
 P_j(X)=(h-X)^{\underline j}(X+j+1)^{\overline{t-j}},
$$

where the underlined and overlined powers are falling and rising factorials. At $X=h-k$, $0\le k\le t$, one has $P_j(h-k)=0$ if $j>k$, and $P_k(h-k)=k!(h+1)^{\overline{t-k}}\ne0$ since $h+t<s$. These $t+1$ polynomials therefore form a basis of degrees at most $t$, whose evaluations on the distinct points $0,\ldots,t$ form an invertible matrix. The rank is $t+1$. This is the classical catalecticant argument applied to these specific coefficients in the hidden characteristic. [Catalecticant rank bounds](https://doi.org/10.1093/imrn/rnaf277) · [Related binomial determinants](https://www.mat.univie.ac.at/~slc/s/s42kratt.pdf)

A weighted sum below this rank threshold agrees with the exact local residue on at most $h$ smooth inputs because the difference is a nonzero degree-at-most-$h$ polynomial. If a fixed formula acts separately on the two fields and falls below both thresholds, its exact global agreement on uniform smooth $\lambda$ is at most $h_p h_q/((p-2)(q-2))$, tending to $1/4$. This bound leaves adaptive sampling, nonlinear combinations, and prediction of a bit of the output open. At $s=1009$ the rank is 253, while the reduction of an unshifted linear power sum needs at least 503 terms.

## The Landen transformation and small real arguments

Writing $F(x)={}_2F_1(1/2,1/2;1;x)$, the classical quadratic transformation is $F(4t/(1+t)^2)=(1+t)F(t^2)$ near zero. Modulo $s$, the Taylor coefficients of $F$ through degree $s-1$ equal those of $D_h$. Multiply the transformation by $(1+t)^{2h}$. Since $2h+1=s$, the right-hand multiplier becomes $1+t^s\bmod s$. After clearing the left denominator, the two polynomials to compare have degree at most $s-1$. Equality through that degree proves

$$
(1+t)^{2h}D_h\!\left(\frac{4t}{(1+t)^2}\right)=D_h(t^2)
\quad\text{in }\mathbf F_s[t].
$$

At any field input with $1+t\ne0$, the prefactor equals 1. Therefore the two arguments have **exactly the same** $F_b$ value modulo $N$ whenever $1+t$ is a unit. This gives constant-many modular operations to transfer values between equivalent inputs if a fast terminal value is available. [NIST DLMF, Landen transformations](https://dlmf.nist.gov/19.8) · [Research on modular truncated hypergeometric transformations](https://www.sciencedirect.com/science/article/pii/S0022247X21006065)

Real closeness to the cusp alone does not provide such a terminal value. For example, $N=35$, $b=3$, take $t=2/(1+35K)$, with positive integer $K$. Then $t^2\to0$ over the reals while $t^2=4\bmod35$ for every $K$. Both the Landen input $4t/(1+t)^2=32\bmod35$ and its output $t^2$ have $F_b=28\bmod35$, while $F_b(0)=1$. Even a quadratic contraction in the real parameter does not license dropping the next modular coefficient. Integer recovery with an additional height/denominator argument would be a different method.

## Does jumping several scalar recurrence steps allow telescoping?

On the lemniscatic curve the exact integral underlying $G$ sums $T_n=H_n/(4n+1)$ with $H_n=\binom{2n}n/4^n$. Consider a rational $R(n)$ intended to replace every aligned $d$-term block by its two endpoints,

$$
 H_{n+d}R(n+d)-H_nR(n)=\sum_{k=0}^{d-1} T_{n+k}.
$$

The input model here is a rational function identity after expressing $H_{n+i}/H_n$ as the product of the $i$ successive ratios $(2n+2j-1)/(2n+2j)$. It covers certificates written in the block index $n=dj+r$ whenever $d$ is invertible in the coefficient field. It makes no assumption about one accidentally easy endpoint.

Write $A_n=H_nR(n)$. For any $d$ invertible in the field, define

$$
 H_nR_1(n)=\frac1d\sum_{i=0}^{d-1}\left(A_{n+i}-\sum_{k=0}^{i-1}T_{n+k}\right).
$$

Taking a one-step difference and using the displayed block identity yields $H_{n+1}R_1(n+1)-H_nR_1(n)=T_n$. Thus the existing one-step characteristic-zero pole obstruction rules out **every** rational endpoint block certificate of this form, even with $d$ chosen per input. Over $\mathbf F_s$ with $1\le d<s$, if $R$ has reduced denominator degree $D$, then the denominator of $R_1$ has degree at most $dD+2d-2$. Take as common denominator the $d$ shifts of the denominator of $R$, the $d-1$ successive even factors from the ratios, and the $d-1$ linear factors $4(n+k)+1$ in the partial sums. The existing local pole argument therefore gives

$$
 dD+2d-2\ \ge\ \lfloor s/4\rfloor.
$$

For example at $s=1009$, a four-step rational certificate needs denominator degree at least 62. This extends the earlier single-step result to growing blocks. It lower-bounds explicit certificate degree and leaves succinct circuits for a large denominator open. The repository separately covered the exponential degree of the binary multisection of the central-binomial generating series. [Previous single-step pole bound](exceptional-elliptic-sum.md#can-the-prefix-telescope-to-a-few-endpoint-values) · [Earlier multisection result](../polylog_factoring_2026_11_27/quadratic-chirp.md#degree-of-a-binary-subsequence-of-the-central-binomial-series) · [Gosper's hypergeometric summation](https://doi.org/10.1073/pnas.75.1.40)

## Comparison and reproducibility

An algorithm allowed to factor $N$ first can use prime-field point counting to obtain $G$, and already improves on $N^{1/4}$ using the published exponent-one-fifth deterministic factoring algorithm alone. These experiments specifically concern evaluation without that preprocessing. The factorial sieve speedup of Costa and Harvey saves a logarithmic factor by omitting candidates with small prime divisors. Elliptic prefix terms at those indices can contribute nonzero values, so that sieve does not transfer as a deletion rule. The rank and telescoping arguments concern specified formulas, and yield no $N^{1/4}$ lower bound for the exact evaluation problem. [Harvey–Hittmeir](https://doi.org/10.1090/mcom/3708) · [Schoof point counting](https://pages.cs.wisc.edu/~cs812-1/Schoof85.pdf) · [Costa–Harvey factorial sieve](https://arxiv.org/abs/1201.2116)

Run `python exact_trace_legendre.py` in this directory with python-flint. It checked 595 exact weighted values against the existing evaluator and both unweighted residues against independent point counts across 89 balanced products. There were 288 ordinary-at-one-or-both reciprocal splits and 444 Landen identities. It checked full Hankel rank and the sparse support bound at 53 primes, including 1009, and tested the algebraic stride-averaging residual identity on 50 rational examples. The mathematical bounds above are uniform. The checks confirm the implementation on these inputs. [Reproduction script](exact_trace_legendre.py)
