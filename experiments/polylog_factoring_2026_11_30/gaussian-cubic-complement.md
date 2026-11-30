# A second cubic splitting character from a Gaussian factor

Take $f(t)=t^3-3t-4$. It has no rational root and has discriminant $-18^2$. Suppose $N=pq$ with distinct primes $p,q$ both 3 modulo 4, $f(m)=0\pmod N$ for a public $m$, and $6f'(m)$ is a unit modulo $N$. For this fixed special family a Gaussian quartic symbol carries part of the algebraic square-root information before either norm has been factored. The complete splitting sign is available when both ordinary norm factorizations are known. [Code](check_gaussian_cubic_sign.py) · [Raw checks](../raw/smoothenum/gaussian_cubic_signs.jsonl)

In $(\mathbf Z/N)[t]$ the quadratic factor paired with the root $m$ is $h=t^2+mt+m^2-3$. Its discriminant $12-3m^2$ times $f'(m)^2$ is $-18^2$ modulo $N$. Put $z=(-m+18i/f'(m))/2$ in the Gaussian ring modulo $N$. The three roots are $m,z,\bar z$. Consequently for an algebraic integer $S$ of this cubic,

$$\operatorname{Norm}_{K/\mathbf Q}(S)\equiv S(m)\operatorname{Norm}_{\mathbf Z[i]/\mathbf Z}(S(z))\pmod N.$$

The evaluation of $S$ extends from the order since $N$ is coprime to its discriminant.

Write $E_N(w)=(w/N)_4$ for the Gaussian quartic Jacobi symbol. It can be evaluated by Gaussian Euclidean division and quartic reciprocity with no factorization of $N$. Both underlying primes are inert in the Gaussian integers. At either prime $p$, the square of the quartic symbol is $w^{(p^2-1)/2}$, which equals the ordinary Legendre symbol of the Gaussian norm of $w$ modulo $p$. Multiplicativity thus gives $E_N(w^2)=(\operatorname{Norm}(w)/N)$ for units. [Damgård and Frandsen on residue-symbol algorithms](https://www.brics.dk/RS/03/8/index.html) · [Quartic reciprocity and supplementary laws](https://jamesrickards-canada.github.io/PDFs/Higher%20Reciprocity%20Laws.pdf)

For a row $A=a-b\theta$, put $r=a-bm$ and $F=\operatorname{Norm}(A)$. Require $rF$ to be a unit modulo $N$. Let $c$ count with multiplicity the primes of negative Jacobi symbol among the factorizations of $|r|$ and $|F|$ together. The row label

$$i^{c} E_N(a-bz)$$

belongs to $\{+1,-1\}$. Its square is 1 by the norm identity on $A$ and $(-1/N)=1$. When $\prod r=X^2$ and $\prod A=S^2$, multiplying the row labels gives $(X\operatorname{Norm}(S)/N) E_N(S(z)^2)=(X/S(m)\,/\,N)$. Hence the product is negative precisely for an exact dependency yielding a proper split.

A direct Euler-criterion reference using the known small test primes agreed with the public Euclidean implementation on all 5,256 checks. On twelve special test inputs we collected smooth linear elements of this cubic, used twelve public character probes in the parity matrix, and took its first 32 dependencies. PARI certified all 384 products as algebraic squares. All predicted outcomes agreed with the verified gcds, comprising 169 splits and 215 trivial outcomes. The factorization routine used to construct the demonstration inputs was outside the test and selected $N$ from divisors of $f(m)$. The predictor received only $N,m$ and the relation data. For an arbitrary input we do not have a cheap procedure that supplies a root of this fixed $f$. The Hilbert-reciprocity construction permits selecting $f$ with a known root for each input. [Hilbert construction](cubic-reciprocity-sign.md)

Run with Python, python-flint, gmpy2 and PARI/GP.

~~~sh
python3 -B experiments/polylog_factoring_2026_11_30/check_gaussian_cubic_sign.py --gp gp
~~~
