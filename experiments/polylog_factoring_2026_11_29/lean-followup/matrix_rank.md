# Public matrices from a polynomial and its composite-power image

The sharp-minor lemma reduces a local rank gap to integer linear algebra. The new test here uses a monic polynomial chosen from the input alone, constructs a small matrix by binary powering, and sometimes factors even when its determinant vanishes modulo the entire input. On balanced semiprimes its mean success probability is \(O(\log^3 B/B)\) per random polynomial, uniformly in the polynomial degree, where \(B\le p,q<2B\). The calculation isolates a limitation of substituting public composite powering for the two hidden Frobenius maps.

## The operator and its cost

For \(N=pq\) with distinct odd primes, choose a uniform monic \(f\) of degree \(d\ge2\) over \(\mathbb Z/N\). In \(A=(\mathbb Z/N)[X]/f\) form the multiplication matrix \(M\) of \(f(X^N)\) in the power basis. Polynomial powering, composition or Horner evaluation, and forming \(d\) columns cost polynomially many operations in \(d,\log N\). Lift the entries to \([0,N)\), compute integer Smith normal form, and take the gcd of each invariant factor with \(N\). This gives a proper factor precisely when the two residue ranks differ. The proof uses divisibility ordering of the Smith invariants. At a prime the unit invariants form an initial segment with length equal to the rank. Integer Smith form has a polynomial bit algorithm. [Lean sharp minors](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/src/Lib/General/Algebra/SharpMinors.lean#L255-L268) · [Kannan and Bachem](https://doi.org/10.1137/0208040)

If the discriminant of \(f\) has Jacobi symbol \(-1\), the numbers of irreducible factors of \(f\) over the two residue fields have opposite parity. A map implementing the separate Frobenius automorphism of \(A\) at each prime would already expose a rank gap in its fixed space. The project previously proved and tested this implication. Here the matrix is computable without this oracle and tests whether the roots are preserved under a public power. Polynomial gcds and powering at a composite exponent are also classical ingredients in Grantham's Frobenius primality test, which has additional stages. An earlier project experiment used a shifted power test in a quadratic algebra; the argument below handles a uniform monic polynomial of every degree. [Earlier fixed-space reduction](../../../notes/nonsmooth_results.md) · [Earlier quadratic power test](../../polylog_factoring_2026_11_27/bounded-quadratic-roots.md) · [Grantham](https://doi.org/10.1090/S0025-5718-00-01197-2)

For \(N=35\), \(f=X^2+4X+16\) has unit coefficients and discriminant \(-48\) of Jacobi symbol \(-1\). The public matrix is
\[
M=\begin{pmatrix}15&30\\20&5\end{pmatrix}.
\]
Its determinant is \(-525\), with gcd 35. Its Smith invariants are \(5,105\), giving gcd 5 from the first invariant. Local nullities are 2 at 5 and 1 at 7.

## Why the gap becomes rare

Let \(s\) denote either hidden prime and \(r=N/s\) its partner. Assume \(s/2<r<2s\). The nullity equals \(\deg\gcd(f(X),f(X^N))\) over \(\mathbb F_s\). Singularity is equivalent to the root set containing both \(\alpha\) and \(\alpha^r\) for some \(\alpha\), since \(f(\alpha^{sr})=f(\alpha^r)^s\). This equivalence for singularity also covers multiple roots. The two gcd degrees agree when $f$ is squarefree; in general Frobenius can raise multiplicities. Put \(g=\gcd(s-1,r-1)\). For uniform monic \(f\) of any degree,
\[
\Pr_s(M\text{ singular})\ \le\ (g+1)/s+7/(s-1).
\]

Here is a count by Frobenius orbits. A fixed irreducible factor of degree \(e\le d\) divides a uniform monic \(f\) with probability \(s^{-e}\). For two distinct irreducibles of degrees \(e,t\) this probability is \(s^{-e-t}\) when \(e+t\le d\), and zero otherwise.

* The zero root contributes at most \(1/s\). For a nonzero root of degree \(e\), first consider \(\alpha^r\) in the same orbit. At \(e=1\) this costs at most \(g/s\). At \(e\ge2\) it requires \(\alpha^{r-s^i}=1\) for some \(0\le i<e\). The number of solutions for each \(i\) is \(h=\gcd(s^e-1,|r-s^i|)\). It also divides \(rs^{e-i}-1\). Taking the smaller bound gives \(h\le2s^{\lceil e/2\rceil}\) for every \(i\), since the primes are distinct and of comparable size. Divide the union bound over the \(e\) exponents by the orbit length \(e\). The contribution to the probability summed over \(e\ge2\) is at most \(2\sum_{e\ge2}s^{-\lfloor e/2\rfloor}=4/(s-1)\).
* If \(\alpha^r\) is in a different orbit of the same degree \(e\), there are at most \(s^e/e\) choices of the first orbit. Both factors divide \(f\) with probability at most \(s^{-2e}\), contributing at most \(1/(s-1)\) in total.
* If \(\alpha^r\) has degree \(t<e\), then \(t\mid e\) and \(\alpha^{r(s^t-1)}=1\). There are at most \(rs^t/e\) degree-\(e\) orbits at each \(t\). Weighting by \(s^{-e-t}\), allowing at most \(e\) choices of \(t\), and summing over \(e\ge2\) gives \(r/[s(s-1)]\le2/(s-1)\).

A rank difference requires singularity at one or both primes. For primes drawn uniformly as distinct primes in \([B,2B)\) we have \(\mathbb E[g]=O(\log^3 B)\). Indeed expand \(g=\sum_{h\mid p-1,\ h\mid q-1}\varphi(h)\). Here \(h\mid|p-q|<B\). Even summing over all integer pairs in the interval costs \(O(\sum_{h\le B}\varphi(h)(B/h+1)^2)=O(B^2\log B)\). The prime number theorem gives order \(B^2/\log^2 B\) prime pairs. The asserted mean coverage follows.

Filtering for Jacobi symbol \(-1\) changes the bound by at most an absolute constant. For a uniform monic polynomial of degree \(d\ge2\) in odd characteristic \(s\), the probability of squarefreeness is \(1-1/s\). The positive and negative discriminant signs are equiprobable among squarefree polynomials: the sign is \((-1)^d\mu(f)\) by the Frobenius permutation on roots, and the degree-\(d\) sum of \(\mu\) is zero by the reciprocal zeta series \(1-sT\). Independence of the two reductions gives acceptance probability \((1-1/p)(1-1/q)/2\). Each accepted query has a guaranteed theoretical Frobenius fixed-space split and the public matrix still has the above small mean coverage. This bound concerns this random-polynomial rank test. Structured inputs and gcds of incidental intermediate entries can implement different tests.

## What projected determinants can recover

For a fixed \(d\times d\) matrix \(M\) of rank \(a\) over \(\mathbb F_s\), take independent uniform \(d\times k\) matrices \(U,V\), \(1\le k\le d\). The exact survival probability is
\[
\Pr[\det(U^\mathsf{T}MV)\ne0]=
\begin{cases}
\prod_{i=0}^{k-1}(1-s^{i-a})(1-s^{i-k}),&a\ge k,\\
0,&a<k .
\end{cases}
\]
In a rank basis the nonzero rows of \(MV\) are a uniform \(a\times k\) matrix. Given their full column rank the last multiplication gives a uniform \(k\times k\) matrix. This proves the formula. If local ranks differ and \(k\) is chosen between them, the lower-rank determinant vanishes and the other survives with probability at least \((1-1/(s-1))^2\). Thus a single public projected determinant with uniform \(k\in\{1,\ldots,d\}\) can reveal a rank gap \(\Delta\) with probability at least \(\Delta/(4d)\) for odd primes. This can help for a matrix accessible by fast bilinear evaluations. Conversely, if both original matrices have full rank, independent projectors produce a singularity with probability at most \(2/(s-1)\) on each side. A polynomial-size menu of these random sketches therefore preserves the asymptotic barrier above on this distribution. The Lean positive-type result treats more general weighted, correlated group orbits with explicit stabilizer hypotheses. [Lean projected determinant bound](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/src/New/Spanning/SecondMoment/PositiveType.lean#L153-L162)

## Reproduction

Run [matrix_rank.py](matrix_rank.py) with Python and python-flint. The matrix construction and Smith extraction take only \(N,f\). For scoring, the check calculates both local gcd degrees directly, with both \(N\) and the partner as exponents, and checks the factor output against the rank difference. Enumeration at \(N=35\) covered all 1,225 monic quadratics. Of the 420 with Jacobi discriminant \(-1\), 374 split using the public matrix. The random runs selected \(d\) uniformly from \(2,4,8\), using 1,800 proposals in each prime range. The extra column restricts the same accepted sample to polynomials for which even taking a gcd with any input coefficient gives no factor.

| Lower endpoint \(B\) | Accepted | Proper factors | Both matrices full rank | Proper factors / accepted with all coefficients units |
|---:|---:|---:|---:|---:|
| 128 | 924 | 62 | 858 | 50 / 874 |
| 1,024 | 877 | 7 | 870 | 7 / 876 |
| 8,192 | 855 | 2 | 853 | 2 / 854 |

An independent exhaustive check verified the projection formula at \(d=2,k=1\) for ranks \(0,1,2\) and primes \(3,5,7\). The average bound supplies the asymptotic conclusion; these small experiments check the construction and its implementation.
