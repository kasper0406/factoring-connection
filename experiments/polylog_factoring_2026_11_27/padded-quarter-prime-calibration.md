# How often the public triangle predicts padded quarter parity

For each $N=pq$ with distinct odd primes, draw a prime $\ell$ uniformly from $(N,2N)$. Put $k=[\ell^{-1}]_N$, $t=k/N$, and use the least nonnegative representative in brackets. The corrected first-quarter parity sign and its public forecast are

$$
H=g((u+1)t)\,g((u-1)t),\qquad
B(t)=1-4\|2t\|,\qquad g(x)=\operatorname{sgn}(\cos 2\pi x),
$$

where $u=1\bmod p$, $u=-1\bmod q$, and $\|\cdot\|$ denotes distance to the nearest integer. The public correction converts predictions between $H$ and the parity query on $N\ell$ without changing their accuracy. [Definition and CRT derivation](fixed-quarter-prime-padding.md)

**Result.** Fix $\delta>0$ and assume $\min(p,q)\ge N^\delta$. On each such input the public sign $\operatorname{sgn}B(t)$ has accuracy $3/4+O_\delta(N^{-c})$ for some $c=c(\delta)>0$. The same accuracy is an upper bound, up to a power-saving error, for the following class of predictors. They may use $k/N$ through a function of polylogarithmic total variation, choose that function by the residues of both $k$ and $\ell$ modulo polylogarithmic moduli, and select different functions on polylogarithmically many intervals of $\ell/N$. The test functions, intervals and moduli may depend on $N$. The public forecast $B$ minimizes mean squared error to the same precision within this class. The probability is over the actual padding primes of this particular $N$.

## The prime sum, including reduced conductors

Write $e_Q(y)=\exp(2\pi i y/Q)$. For $(a,Q)=1$, Fouvry and Shparlinski bound the sum of $e_Q(a\bar\ell)$ over primes coprime to $Q$, where the bar denotes inversion modulo $Q$. For $X^{3/4}\le Q\le X^{4/3}$ their large-denominator bound is

$$
\ll_\epsilon (X^{15/16}+Q^{1/4}X^{2/3})Q^\epsilon .
$$

Their medium-denominator bound, valid for every $Q\ge2$, is

$$
\ll \tau(Q)^{1/2}Q^{-1/2}X\log^2(2X)
 +\tau(Q)Q^{1/4}X^{4/5}\log^{3/2}(2X).
$$

Section 3.1 permits prime prefixes $\ell\le X$ in both bounds. Taking a difference gives an absolute estimate uniform over every interval inside $(N,2N)$, including short intervals. The error is measured against the full dyadic cohort. [Fouvry–Shparlinski, *On a ternary quadratic form over primes*, §§3.1–3.3, Theorems 3 and 4 in the authors' version](https://www.imo.universite-paris-saclay.fr/~etienne.fouvry/Fou-Shpar-Ternary-form.pdf#page=10)

For every fixed $C$, every nonzero frequency of reduced conductor $N^\delta\le Q\le N\log^C N$ consequently gives a sum $O_{\delta,C}(N^{1-2\eta})$ for some $\eta>0$, uniformly in its numerator. To see this, use the second bound at $Q\le X^{3/4}$. Its two terms have exponents at most $1-\delta/2+o(1)$ and $79/80+o(1)$ when $X\asymp N$. For larger $Q$ the first bound gives $N^{15/16+o(1)}$. Dividing by $\pi(2N)-\pi(N)\asymp N/\log N$ leaves $O_{\delta,C}(N^{-\eta})$.

## Equidistribution of the hidden phase

Let $d,e\le\log^C N$ be positive integers, for the public residues of $k$ and $\ell$ respectively. For large $N$ each is coprime to $N$. Introduce

$$
w=[d^{-1}k]_N/N,\qquad x=[(u+1)k]_N/N .
$$

Then $t=\{d w\}$ and $k\equiv-N\lfloor d w\rfloor\bmod d$. In particular all public functions of $k\bmod d$ are readable from the $d$ intervals of $w$. A Fourier mode $(h,m)$ in $(w,x)$ has numerator $v=h d^{-1}+m(u+1)\bmod N$ multiplying $\ell^{-1}$. The two residues of $d v$ are

$$
h+2dm\bmod p,\qquad h\bmod q.
$$

Take $|h|,|m|\le L=\lfloor N^\kappa\rfloor$ for $0<\kappa<\min(\delta/3,\eta/2)$. If $v=0$, the bound on $|h|$ first forces $h=0$ and the bound on $|2dm|$ then forces $m=0$. For every other pair its reduced conductor $r=N/\gcd(v,N)$ lies in $\{p,q,N\}$. This step includes modes divisible by an entire prime factor. Equivalently, in the original sign-product expansion $a(u+1)+b(u-1)+j$, a low mode can vanish only when $a+b=0$ and $2a+j=0$. These terms give the public triangle.

Fix a subinterval $I$ of $(N,2N)$ and one unit class $\ell\equiv a\bmod e$. Write $\nu$ for the prime measure on $(w,x)$ of this slice, normalized by the number of primes in the **full** interval, and let $\alpha=\nu([0,1)^2)$. The residue filter has the exact Fourier expansion

$$
\mathbf1_{\ell\equiv a\bmod e}
  = \frac1e\sum_{s=0}^{e-1} e_e\big(s(\bar\ell-\bar a)\big)
$$

with bars taken modulo $e$. Each term in a nonzero low mode of $\nu$ has primitive conductor $Q=r\,e/\gcd(s,e)$ since $r$ and $e$ are coprime. The sum bounds just proved apply uniformly. Every prime in $I$ exceeds $e$ and every divisor of $N$, so no exclusions arise when passing to this conductor. The coefficients of the filter have absolute sum one. Thus each nonzero low Fourier coefficient of $\nu$ is $O_{\delta,C}(N^{-\eta})$. The constant coefficient is exactly $\alpha$, even for an empty slice.

The two-dimensional Erdős–Turán–Koksma inequality now gives rectangle discrepancy

$$
\sup_{R\ {\rm rectangle}}
 |\nu(R)-\alpha\,{\rm area}(R)|
 \ll L^{-1}+N^{-\eta}\log^2(2L) =: D .
$$

One may apply the inequality to $\nu/\alpha$ and multiply through by $\alpha$ when the slice is nonempty. For $\alpha=0$ the estimate holds directly. This bound keeps its normalization as $I$, the residue and the hidden root vary.

## Which public scores it calibrates

In these coordinates $H=g(x)g(x-2d w)$. Under uniform $x$ its conditional mean at $w$ is exactly $B(\{dw\})$, by the overlap length of two half-circles. Uniformly over every interval $J$ in $w$,

$$
\left|\int \mathbf1_J(w)H\,d\nu
      -\alpha\int_J B(\{dw\})\,dw\right|
 \ll (1+d)\sqrt D .
$$

For a direct proof divide $J$ into at most $\lceil D^{-1/2}\rceil$ equal strips of width at most $\sqrt D$. In each strip the two moving endpoints of $g(x-2dw)$ vary by at most $2d\sqrt D$. Freezing them at the left endpoint gives a union of a bounded number of rectangles for each sign. The possible change is contained in a bounded number of further rectangles per strip with total area $O(d\sqrt D)$ across all strips. Summing the discrepancy errors gives $O(\sqrt D)$. The fixed endpoints of $g(x)$ cause no extra motion. Applying one-dimensional summation by parts to the marginal of $w$ also bounds the discrepancy for $\mathbf1_J(w)B(\{dw\})$, since this function has variation $O(1+d)$. Consequently the same slice bound holds for $\int\mathbf1_J(H-B)\,d\nu$.

More explicitly, allow a score $P$ of absolute value at most one. On each member of an interval partition in $\ell/N$, and at each pair of residues $(k\bmod d,\ell\bmod e)$, let $P$ be an arbitrary function of $t$ of variation at most $V$. If the partition size and $V$ are each at most $\log^C N$, then

$$
\big|\mathbb E_{\ell}[(H-B)P]\big|
 \ll_{\delta,C} N^{-c(\delta)}
$$

for some $c(\delta)>0$. Indeed on each of the $d$ intervals giving the residue of $k$, the map $w\mapsto t$ is affine increasing. Integration by parts costs at most $O(1+V)$ times the interval estimate there. Summing over residues and prime intervals costs only polylogarithmic factors. This proof accounts for score discontinuities on individual prime samples through interval discrepancy.

For a sign decision $P$, its accuracy is $(1+\mathbb E[HP])/2$ and $\mathbb E[BP]\le\mathbb E|B|$. For $P=\operatorname{sgn}B$ equality holds. The marginal estimate gives $\mathbb E|B|=1/2+O(N^{-c})$ and $\mathbb E B^2=1/3+O(N^{-c})$, since $B(t)$ is uniform on $[-1,1]$ for uniform $t$. For real scores the squared-error identity becomes

$$
\mathbb E(H-P)^2=\tfrac23+\mathbb E(P-B)^2+O_{\delta,C}(N^{-c}).
$$

The corresponding Brier loss for the probability $(1+B)/2$ is $1/6+O(N^{-c})$. The result allows input-dependent, discontinuous predictors within the stated complexity of variation. Functions of unrestricted arithmetic complexity in the raw integers are outside this calibration.

Finally, for any reported sign $T$ one has $T(H-B)\ge1-|B|-2\mathbf1_{T\ne H}$ pointwise. Therefore an error rate at most $1/4-\epsilon$ on the padding primes gives mean residual at least $2\epsilon-O_\delta(N^{-c})$. The masked Fourier reduction can exploit this margin. The public sign already has error $1/4+O_\delta(N^{-c})$. [Masked Fourier reduction](fixed-quarter-prime-padding.md)

## Removing the power lower bound on the factors

For any fixed $A,C>0$, all the calibration conclusions hold to error $O_{A,C}((\log N)^{-A})$ whenever $\min(p,q)>(\log N)^J$ with $J=8(A+7C+10)$. Take $L=\lfloor(\log N)^M\rfloor$ with $M=2(A+5C+2)$. Then $2dL+L<\min(p,q)$ for large $N$, as required to rule out a zero mixed frequency. Every resulting conductor satisfies $Q>(\log N)^J$ and $\tau(Q)\le4e\le4(\log N)^C$. Below $X^{3/4}$ the medium-denominator theorem, divided by the full prime count, bounds each exponential average by

$$
O_C\big((\log N)^{3+C/2-J/2}+N^{-1/80+o(1)}\big).
$$

Above $X^{3/4}$ the power saving still applies. The rectangle bound therefore gives $D=O((\log N)^{-M})$, including its $\log^2(2L)$ factor. Integrating the scores costs at most $O((\log N)^{5C}\sqrt D)$ after summing over prime intervals, the $e$ residue classes, the $d$ strips, the allowed variation and the moving-boundary factor $1+d$. This proves the stated inverse-log precision. Trial division through $(\log N)^J$ either supplies a factor or establishes this hypothesis in polynomial bit time for fixed $A,C$. In particular the fixed noisy recovery threshold applies after this preprocessing to every odd product of two distinct primes.
