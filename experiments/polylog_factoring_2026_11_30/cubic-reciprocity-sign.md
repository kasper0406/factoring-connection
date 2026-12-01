# A public splitting character for monic cubic NFS relations

For suitably chosen monic NFS polynomials, quadratic reciprocity in the number field computes the Jacobi symbol of the *algebraic square root*, even though we have only the factorization data of the individual sieve rows. On a semiprime with both primes 3 modulo 4 this gives an exact split bit for every true square dependency. The polynomial conditions below can be imposed using two rotations modulo 8 when $N\equiv1\pmod4$. The calculation is unconditional. [Source](cubic_reciprocity_sign.py) · [Exact results](../raw/smoothenum/cubic_reciprocity_sign.jsonl)

## The construction

Take $N=pq$ for distinct odd primes, $N\equiv1\pmod4$. Let $m=\lfloor N^{1/3}\rfloor$ and initially write $f(x)=x^3+c_2x^2+c_1x+c_0$ with $f(m)=N$ using centered base-$m$ digits on the two low terms. Put $g(z)=-f(m-z)$. Replace $f$ by $f+(x-m)(ax+b)$ so that

$$g(z)\equiv z^3+2z^2+z-N\pmod8.$$

The two adjustable coefficients of $g$ change by $-a$ and $am+b$. Take representatives $a,b$ of absolute value at most four. The change keeps $f(m)$ fixed and the coefficients $O(m)$. It can change practical smoothness yield. With these centered digits $c_2$ is initially bounded by a small absolute constant. For large $m$, the tests $3m+c_2>0$ and $f'(m)>0$ hold after rotation, and the implementation checks them directly. Then $f(m+t)=N+f'(m)t+(3m+c_2)t^2+t^3>0$ for $t\ge0$.

The reduction $g\bmod2=z^3+z+1$ is irreducible and separable. Thus $f$ is irreducible over $\mathbf Q$, its discriminant is odd, and 2 is inert and unramified in $K=\mathbf Q(\theta)$, $f(\theta)=0$. Write $\delta=m-\theta$. It is totally positive and $\operatorname{Norm}(\delta)=N$. Moreover

$$\delta(\delta+1)^2\equiv N\pmod{8\mathcal O_K}.$$

At the unique dyadic place $\delta+1$ is a unit, and every element of $1+8\mathcal O_{K,2}$ is a square by Hensel's lemma. Consequently $\delta$ has dyadic square class $N$. For $N\equiv1\pmod8$ it is a local square. For $N\equiv5\pmod8$ it gives an unramified quadratic extension, since the class of $5$ gives the unramified quadratic extension of $\mathbf Q_2$ and the cubic base change is unramified. The dyadic Hilbert symbol $(\delta,u)_2$ is therefore 1 for every dyadic unit $u$ in both cases. A primitive row $\alpha=a-b\theta$ is a dyadic unit because $\bar\theta$ has degree three over $\mathbf F_2$. An exact square root of a product of these rows is also a dyadic unit.

For convenient specialization of algebraic integers at $m$ assume $\gcd(N,\operatorname{disc} f)=1$, which can be checked publicly. The principal ideal $(\delta)$ has norm $pq$ and therefore is the product of degree-one prime ideals of exponent one above $p$ and $q$. Reduction there sends $\theta$ to $m$. Require $\gcd(a-mb,N)=1$ for participating rows. This makes each $\alpha$ a unit at both distinguished ideals.

## Row weights and proof

For each primitive linear row put $r=a-mb$ and $F=\operatorname{Norm}(a-b\theta)$. Compute the integers

$$U=\sum_{\ell:(\ell/N)=-1} v_\ell(|r|),\qquad
T=\sum_{\ell\mid F:\,((m-a/b)/\ell)=-1} v_\ell(|F|).$$

The first symbol is Jacobi, the second Legendre. Every prime dividing $F$ is odd and prime to $b$ by primitivity and monicity. If $m-a/b=0\bmod\ell$ then $\ell$ divides $f(m)$ and $r$, excluded by the unit condition. Both weights use the ordinary rational factorizations returned by the lattice siever, including multiplicities.

For each odd prime ideal $\mathfrak l$ above $\ell$ dividing $\alpha$, the image of $\theta$ is $a/b$ in its residue field. The quadratic character of $\delta$ there is $((m-a/b)/\ell)^{f_{\mathfrak l}}$, where $f_{\mathfrak l}$ is the residue degree. The norm identity gives $v_\ell(|F|)=\sum_{\mathfrak l\mid\ell}f_{\mathfrak l}v_{\mathfrak l}(\alpha)$. This observation also applies at discriminant and index primes. It avoids choosing generators of prime ideals or distributing a norm valuation amongst multiple exceptional ideals.

Apply Hilbert reciprocity to $(\delta,\alpha)$. At the real and dyadic places its value is 1. At the two distinguished primes the product of symbols is $(r/N)$. At the other odd places it is the product of the residue characters of $\delta$ raised to the valuations of $\alpha$. This gives $(-1)^T=(r/N)=(-1)^U$ since $(-1/N)=1$. Store the one-bit label $h=(U-T)/2\bmod2$.

Now let $\prod_i r_i=X^2$ in $\mathbf Z$ and $\prod_i \alpha_i=S^2$ in $K$. The valuations of $S$ are half the summed valuations of the rows. Use the Hilbert product formula again, this time with $S$. For a given prime ideal, every row that has positive valuation there has the same root $a/b$ modulo its underlying rational prime. Hence the weighted valuation sum for $S$ gives exactly $(-1)^{\sum_i T_i/2}$, even at discriminant primes. Reciprocity identifies this with $(S(m)/N)$. Similarly $(X/N)=(-1)^{\sum_i U_i/2}$. Therefore

$$\left(\frac{X/S(m)}{N}\right)=(-1)^{\sum_i h_i}.$$

This is a character of an actual congruence of squares. False parity dependencies can still fail the algebraic square test. If $p,q\equiv3\pmod4$, the Jacobi symbol of a square root of unity is negative exactly at the two mixed CRT sign patterns, proving the splitting test. For $p,q\equiv1\pmod4$ all four possible roots of unity have positive Jacobi symbol and the test is silent. Since all choices of the global square root differ by a global sign, the Jacobi symbol is independent of that choice. The procedure identifies fruitful dependencies among certified squares. Obtaining the numerical factor from a selected dependency in this implementation still uses one algebraic square root and a gcd.

An unramified, odd, completely split free prime $s$ can be included as the row $\alpha=r=s$. Then $U=\mathbf 1_{(s/N)=-1}$ and $T$ counts the roots $t$ of $f$ modulo $s$ for which $((m-t)/s)=-1$. The primitive-row experiment below uses no free rows.

The same local construction is available in odd degree $d$. Lift a monic irreducible $h$ of degree $d$ over $\mathbf F_2$ to a monic integer polynomial with constant term $\pm1$. If $\eta$ is one of its roots, let $H$ be the minimal polynomial of $\eta^2$. The degree is still $d$ because the reduction of $\eta^2$ has degree $d$; $H$ reduces to $h$ modulo 2 and $\operatorname{Norm}(\eta^2)=1$. Prescribe the shifted polynomial of $\delta$ modulo 8 to equal $N^d H(z/N)$. The constant term is $(-1)^d N^d\equiv(-1)^dN\bmod8$. In the unramified completion, Hensel lifting of the simple root identifies $\delta/N$ modulo 8 with a square; it is therefore a local square. The $d-1$ other lower coefficients of the shifted polynomial can be set modulo 8 by a rotation $(x-m)h_1(x)$ of degree at most $d-1$. Total positivity is an additional real condition. Only the cubic was tested.

## Before residual cofactor factorization

The algebraic symbol for an odd divisor $\ell$ of the norm equals $(D/\ell)$ for the single numerator $D=b(mb-a)$, since multiplication by $b^2$ preserves quadratic character. For an odd rational-side divisor use $D=N$ by reciprocity. After dividing out all primes up to $B$, a residual odd cofactor $C$ of size $C<(B+1)^3$ has at most two prime factors counted with multiplicity. If $(D/C)=-1$, **exactly one** of its prime factors has negative symbol. No split of $C$ is needed to determine its weight. For a prime $C$ the weight is immediate. For any square $C=k^2$ it is $2\mathbf 1_{(D/k)=-1}\bmod4$. When both sides have determined weights, this computes the exact row label before any remaining composite cofactor has been split. The nonsquare, two-prime, positive-symbol case can contribute either zero or two and the Jacobi test does not decide between them.

We reconstructed the norm and rational value from $(a,b)$ before giving the masked calculation any CADO factor list. After trial division through 1200, it resolved **7,782 of 11,270** accepted-row labels, including **3,666 of 7,154** rows with at least one composite residual cofactor. Of these, 3,644 used the opposite-character semiprime shortcut on at least one side. This is retrospective coverage of the native siever's survivors. It is not a raw-candidate acceptance rate or a time-to-factor improvement. Before this partial factorization, generic Jacobi evaluation supplies each weight only modulo 2 whereas the row label needs their difference modulo 4.

## Checks and sources

We generated twelve independent 64-bit balanced semiprimes, three for each prime-residue pair $(3,3),(3,7),(7,7),(1,5)\bmod8$. Factors were used solely to generate the test integers and check the expected class. CADO's native lattice siever supplied primitive linear rows of the constructed cubic. The checker verified the norm and rational factorizations, row-weight parity and any tag recovered from masked cofactors. The parity matrix included rational signs, rational and prime/root valuations, and 16 auxiliary field characters. The first twelve independent parity dependencies per input were sent to PARI for an exact square test. Each computed root was squared back in the number field and mapped to the modulus. The checker independently multiplied rational values, checked the integer square, modular congruence, Jacobi symbol and proper gcd.

| Inputs | Rows | Exact square dependencies | Agreement with modular Jacobi | Split outcomes |
| --- | ---: | ---: | ---: | --- |
| 9 Blum semiprimes | 8,470 | 108 | 108/108 | 57 negatives split, 51 positives trivial |
| 3 controls with both primes 1 mod 4 | 2,800 | 36 | 36/36 | All labels positive, 15 split |

Across both sets, 3,496 rows had a norm divisible by an algebraic discriminant prime. The proof covers the weights on such rows. For the experiment the parity matrix used the simpler prime/root encoding and PARI certified all resulting squares independently. No end-to-end performance claim follows from prediction accuracy.

The reciprocity law used here is classical. Friedlander, Iwaniec, Mazur and Rubin give the Hilbert reciprocity and quadratic residue formulas, including control of the dyadic and real corrections, in §2 of *The spin of prime ideals*. Lenstra treats computing ordinary Jacobi symbols in algebraic number fields. The earlier project report gives an abstract splitting functional requiring detailed multiplicative coordinates. The additional step here is choosing the principal element $m-\theta$ and controlling its local square class so the functional can be evaluated from ordinary smooth norms. Targeted literature searches for NFS dependency selection using quadratic or Hilbert reciprocity located those ingredients and standard NFS square-root treatments, without confirming precedence for this exact specialization. [Friedlander et al.](https://www.math.uci.edu/~krubin/preprints/spin.pdf) · [Lenstra](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1995g/art.pdf) · [Earlier project result](../../notes/detGRH_codex1_report.md) · [Buhler, Lenstra and Pomerance](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1993e/art.pdf)

To reproduce, supply the directory containing native CADO 3.0.0 makefb and las and an installation of PARI/GP. Python needs python-flint and gmpy2. The run did not invoke the Riemann hypothesis or require a quartic symbol.

~~~sh
PYTHONHASHSEED=0 python3 -B experiments/polylog_factoring_2026_11_30/cubic_reciprocity_sign.py /usr/local/lib/cado-nfs-3.0.0/sieve --gp gp
~~~
