# Literature search on one high elliptic derivative modulo an unfactored integer

Search date 29 November 2026. The input is an odd composite modulus $N$, the public curve and coordinate $u$, and an odd order $a$ given in binary. On $y^2=f(x)$ put $Dx=2y$, $Dy=f'(x)$ and write $D^a x=yP_a(x)$. The requested value is $P_a(u)$, including at branch points where direct division by $y$ would be invalid. The factoring reduction uses a small public coefficient algebra when the CM curve has no public scalar model. I found no published classical algorithm for this value with cost polynomial in the bit lengths of the inputs, and no lower bound for an arbitrary algorithm at one chosen order. The existing composite-modulus evaluator costs quasi-linear time in $a$ at fixed algebra degree. A separate two-determinant factor search already costs roughly the square root of the smaller prime in ring operations. [Original target](cm-derivative-value.md) · [Existing evaluators and bounds](elliptic-determinants.md) · [Dyadic orders that suffice for factoring](lean-followup/oriented-cm.md)

## What turned up in the literature

| Source | Result and applicability |
|---|---|
| Fukushima, *Recursive computation of derivatives of elliptic functions* (2013) | Addresses higher derivatives with respect to the elliptic argument directly, including Weierstrass and Jacobi functions. The recursions use lower derivatives. The paper gives no procedure logarithmic in the requested order for the integral derivative over a composite ring. [Paper](https://www.sciencedirect.com/science/article/pii/S0096300313006152) |
| Bostan–Morain–Salvy–Schost, *Fast algorithms for computing isogenies between elliptic curves*, Theorem 1 and §3 | Computes the first $n$ Laurent coefficients of $\wp$ in $O(M(n))$ field operations in characteristic zero, with a sufficiently-large-characteristic version. Here $M(n)$ is the cost of multiplying degree-$n$ polynomials. This is an exact and fast prefix algorithm. Our order goes through a hidden characteristic, where ordinary Taylor denominators can fail to be units. [Paper](https://cs.uwaterloo.ca/~eschost/publications/BoMoSaSc06.pdf) |
| Bostan–Mori and Bostan–Gaudry–Schost | For a specified constant-coefficient recurrence of order $d$, one term costs $O(M(d)\log a)$ operations. Fixed-size polynomial-coefficient matrix recurrences admit baby-step/giant-step evaluation. The repository's related determinant falls in the latter class. Its value differs from $P_a(u)$. The scalar's existing resolvent has growing degree. [Linear recurrence](https://arxiv.org/abs/2008.08822) · [Polynomial-coefficient recurrences and Cartier–Manin](https://specfun.inria.fr/bostan/publications/BoGaSc07.pdf) |
| Bostan–Caruso–Christol–Dumas, *Fast coefficient computation for algebraic power series in positive characteristic*, Theorems 3.4 and 4.1 | Gives logarithmic dependence on the index, with additional characteristic-dependent cost, softly linear in $\sqrt{s}$ in the finite-field version for fixed input degrees and fixed extension degree. Uses an algebraic series and base-$s$ digits for a supplied prime characteristic $s$. Our additive elliptic parameter has a meromorphic, transcendental kernel in characteristic zero. Known-prime folding of the integral derivatives uses $D^s=H_sD$ and still leaves the reduced index to evaluate. [Paper](https://arxiv.org/abs/1806.06543) · [Local derivative identity](cm-derivative-value.md) |
| Kinoshita–Li, *Power series composition in near-linear time* (2024) | Works over arbitrary commutative rings for truncated polynomial composition. It can accelerate a precision-$a$ computation. Its complexity still depends on the precision even if one wants one coefficient of a compositional inverse. [Theorem 1](https://arxiv.org/abs/2404.05177) |
| Katz, *The congruences of Clausen–von Staudt and Kummer for Bernoulli–Hurwitz numbers*, and Ônishi, *Generalized Bernoulli–Hurwitz numbers and the universal Bernoulli numbers* | Give prime-local information on elliptic and related coefficients. Ônishi explicitly uses formal inversion and analyzes denominators. These are precedents for the coefficient calculation below. They do not supply an algorithm taking an unfactored modulus and returning the translated coefficient at arbitrary public $u$. [Katz](https://web.math.princeton.edu/~nmk/old/congKlvS.pdf) · [Ônishi, §§1–3](https://www.mathnet.ru/links/2ad704ec0a51283dae44957fbfa61a60/rm9441_eng.pdf) |
| Bannai–Kobayashi–Tsuji on the CM elliptic polylogarithm | Expresses specializations at torsion points using $p$-adic Eisenstein–Kronecker numbers under good ordinary reduction at the chosen $p$. This supplies a local description at ordinary primes. It presupposes the prime and imposes a torsion-point restriction. [Paper](https://www.numdam.org/articles/10.24033/asens.2119/) |
| Tal, ECCC TR26-211 (2026) | Improves modular-factorial time for many **supplied prime moduli** via Jacobi sums and divisors of cyclotomic values. The stated prime-power extension also takes the prime as input. It does not evaluate the elliptic coefficient or the factorial modulo an unfactored semiprime. [Report and hypotheses](https://eccc.weizmann.ac.il/report/2026/211/) |

I also checked the earlier project results on the Katz derivative package, the normalized Kiepert determinant and its derivative, duplication of a point on a CM curve, and sparse formal-group probes. The group law can fast-forward a point and a normalized division polynomial. In the project's $N=35$ example the latter is a unit at both primes while the requested derivative exposes 7. The calculations below concern doubling the **order at a fixed coordinate**. The search covered isolated elliptic derivatives, Bernoulli–Hurwitz and translated coefficients, elliptic formal logarithms, coefficient extraction, polynomial recurrences, and elliptic addition laws, including recent algorithms and technical reports. It is a targeted search, with no claim of exhaustive coverage. [Determinant comparison](elliptic-determinants.md) · [CM point doubling](lean-followup/doubling-cm.md) · [Formal-group probes](lean-followup/formal-frobenius.md)

## An exact coefficient and a choice of order that removes the factorial

Over characteristic zero write the curve as $y^2=x^3+Ax+B$. In the Legendre family this takes a translation of $x$ and division by 3, allowed after testing 3 as a factor. Use the corresponding translated public $u$. Let $x(z)=\wp(z)$, $2y(z)=\wp'(z)$ and $K_u(z)=1/(\wp(z)-u)$. Subtract the Weierstrass addition identities at $w+z$ and $w-z$ with $u=\wp(w)$. The odd derivative series divided by $y(w)$ equals $K'_u(z)$. Comparing coefficients gives the polynomial identity

$$
P_{2k+1}(u)=(2k+2)!\,[z^{2k+2}]K_u(z).
$$

The identity extends to all $u$ because its two sides are polynomials in $u$. For a second representation choose $t=1/\sqrt{\wp(z)}=z+O(z^5)$. The inverse series is $z=L(t)=\int_0^t(1+Av^4+Bv^6)^{-1/2}\,dv$. Substitution into $K_u=t^2/(1-ut^2)$ and Lagrange inversion give, for even $m=2k+2$,

$$
[z^m]K_u(z)=\frac2m[t^{m-2}]\frac{(L(t)/t)^{-m}}{(1-ut^2)^2}.
$$

These are characteristic-zero identities. The raw derivative is integral. A normalized rational coefficient whose denominator shares a factor with $N$ has no direct reduction modulo $N$. [Weierstrass addition formula](https://dlmf.nist.gov/23.10.E1) · [Elliptic addition and uniformization](https://purehost.bath.ac.uk/ws/portalfiles/portal/78679978/eeo14_arxiv.pdf) · [Lagrange inversion in the Bernoulli–Hurwitz setting](https://www.mathnet.ru/links/2ad704ec0a51283dae44957fbfa61a60/rm9441_eng.pdf)

**Balanced semiprime observation.** Suppose $N=pq$ with odd primes $p<q<2p$. The endpoint $q=2p-1$ is caught by the public square test $8N+1=(4p-1)^2$. Otherwise choose the largest even $m\le\sqrt{2N}$, using only $N$. Since $q\le 2p-3$, $(q+1)^2\le 2pq$ and $\sqrt{2pq}<2p$. Thus $q<m<2p$. Both primes occur exactly once in $m!$, so $m!/N$ is a unit modulo $N$. Consequently

$$
C=N[z^m]K_u(z)=\frac{P_{m-1}(u)}{m!/N}
$$

is integral at both primes and has exactly the same gcd with $N$ as the requested derivative. For a free coefficient algebra the same unit scales every coordinate. Computing this single scaled coefficient would suffice for the balanced factoring reduction, even without computing $m!$ or its quotient. Recovering the exact derivative would also require the unit. At $N=187$ the public rule gives $m=18$. On $y^2=x^3-35x-98$ at $u=0$ the coefficient is $-266854/99$, the scaled residue is 136, and the integral derivative is 17 modulo 187. Both yield the factor 17. The coefficient here was computed by exact arithmetic.

**Where the factors enter.** Put $c_i=[t^i](1+At^4+Bt^6)^{-1/2}$, so $L(t)/t=\sum c_it^i/(i+1)$. The $c_i$ only introduce powers of 2 in their denominators for integral $A,B$. Through degree $m-2$, the only possible nonunit integration denominators are $p$ and $q$. Let $U$ be the truncation of $L(t)/t$ with the two corresponding terms deleted. A product of any two deleted terms starts at degree $2(p-1)>m-2$. Expanding $(L(t)/t)^{-m}$ to first order in those terms, multiplying by $N$, and reducing gives

$$
C\equiv -2[t^{m-2}]\frac{U^{-m-1}}{(1-ut^2)^2}
          \big(q c_{p-1}t^{p-1}+p c_{q-1}t^{q-1}\big)\pmod N.
$$

This is a description of the signal using the prime labels. Computing $U$ by locating either exceptional denominator would already split $N$. The research opening is to evaluate their **combined contribution** from the original algebraic differential and the public order, in an integral representation. There are no higher products of exceptional terms to compute in this range. Scanning the integration denominators or expanding through degree $m$ still costs an order that grows with the primes. The equality of gcds and the two-term expansion are deductions here. I found no efficient method for that combined evaluation in the cited literature.

## Limits of recurrence and order doubling

**Polynomial-coefficient linear recurrences.** For any fixed smooth complex curve and finite $u$, the nonconstant elliptic function $K_u(z)$ has a pole over $u$ and all its lattice translates. A solution of a linear differential equation with polynomial coefficients can have finite-plane singularities only at the finitely many zeros of its leading coefficient. If $k\mapsto P_{2k+1}(u)$ satisfied a fixed finite-order linear recurrence with polynomial coefficients over characteristic zero, dividing by $(2k+2)!$ would preserve this property by shifting factorial ratios. Its ordinary generating series would be D-finite. Substituting $z^2$ and multiplying by $z^2$ would make $K_u(z)$ D-finite, a contradiction. This argument concerns a single recurrence for every $k$. It leaves algorithms specialized to the modulus or to dyadic orders open. [Stanley on differentiably finite series](https://math.mit.edu/~rstan/pubs/pubfiles/45.pdf) · [Huang–Kauers on their singularities](https://cs.uwaterloo.ca/~h2huang/Papers/HuKa2018.pdf)

**Doubling from one scalar.** Work in characteristic zero and write $Q_k=P_{2k+1}/(2k+2)!$. With $Z=z^2$ set $S(Z)=1/(z^2\wp(z))=1+(A/5)Z^2+(B/7)Z^3+O(Z^4)$. The kernel identity gives

$$
[u^{k-d}]Q_k(u)=[Z^d]S(Z)^{k-d+1},\qquad 0\le d\le k.
$$

Thus a fixed number of leading normalized coefficients can be obtained with a fixed truncation and $O(\log k)$ ring multiplications by powering in the truncated ring. The complete scalar evaluation also uses coefficients far below the leading term. In particular $Q_k$ is monic, has no $u^{k-1}$ term, and its next coefficients are $(k-1)A/5$ and $(k-2)B/7$ at degrees $k-2$ and $k-3$ respectively for $k\ge3$. If $Q_{2k}=R_k(Q_k)$ as functions of $u$ for some rational $R_k$, then $R_k$ has no finite pole and degree two, so it is $X^2+bX+c$. For $k\ge3$, comparing the coefficient at $u^{2k-2}$ gives a discrepancy $A/5$ if $A\ne0$. If $A=0$, smoothness gives $B\ne0$ and at $u^{2k-3}$ the discrepancy is $2B/7$ for $k\ge4$. The same exclusion holds for the unnormalized polynomials by scalar rescaling in characteristic zero. A law can still use the coordinate, auxiliary values, or modulus-specific identities. [Laurent expansion](https://dlmf.nist.gov/23.9)

There is also a direct example over a composite ring. On the same discriminant $-7$ curve modulo 253, the coordinates $21$ and $35$ both have $P_9=227$. At order 17 they give $46$ and $189$, with gcds $23$ and $1$. Even the factor-revealing gcd at the next dyadic stage cannot be determined from the current scalar alone for these inputs.

I tested a wider concrete family. Let $V_j=P_{2j+1}(u)$. Permit any polynomial of total degree at most two in $(V_{k-1},V_k,V_{k+1})$ with coefficients of degree at most two in the public coordinate $u$. At each of $k=16,32,64$ on this CM curve the 30 candidate polynomials and $V_{2k}$ have joint rank 31, both over $\mathbb F_{1009}$ and over $\mathbb F_{1013}$. One full-rank reduction proves independence over $\mathbb Q$ for these integer polynomials. This excludes that proposed identity even with separately chosen coefficients at those three orders. It leaves rational formulas with coordinate-dependent denominators, other auxiliary quantities, and congruences confined to the required modulus open.

## Reproduction

Run `python check_derivative_literature.py` with python-flint installed. The test compares direct integral differentiation with the kernel and the Lagrange formula in 400 exact rational cases. It checks 332 instances of the scaled-coefficient and first-order identities across 83 balanced prime pairs, including residues with gcd 1, a proper factor, or the whole modulus. The checks use labels and full expansions to verify the formula. They do not benchmark a hidden-prime evaluator. [Runnable check](check_derivative_literature.py)
