# A test for families that already encode the divisor

The [five-row example](README.md) has two different kinds of structure. Its rows form a minimal dependency, yet the input admits a polynomial factorisation in the parameter. There is a general reason for the second phenomenon.

## A sign partition over the polynomial ring

Let $M,A,B$ belong to $\mathbb Z[t]$, with $M$ nonconstant and primitive. Suppose

$$M\mid (A-B)(A+B)\quad\text{in }\mathbb Z[t].$$

This holds for a polynomial parameterisation with input $M$, row roots $a_i$, $A=\prod a_i$ and an identity $B^2=\prod_i(a_i^2-k_iM)$ with polynomial data. Consider integral specialisations with $|M(t)|>1$ and $\gcd(2A(t),M(t))=1$.

If a nonconstant irreducible factor of $M$ divides both signs over $\mathbb Q[t]$, take its primitive representative $P$. Gauss's lemma gives divisibility over the integers too. At every admissible specialisation $P(t)$ divides both $2A(t)$ and $M(t)$, hence $P(t)=\pm1$. This gives only finitely many parameters.

Otherwise assign each irreducible power in $M$ to the unique sign it divides, including the full multiplicity. Unique factorisation and primitivity give integer polynomials $M_-,M_+$ with

$$
M=M_- M_+,\qquad M_-\mid A-B,\qquad M_+\mid A+B.
$$

At every admissible integer $t$, each prime dividing $M(t)$ divides at most one sign. Thus the two integer gcds are exactly $|M_-(t)|$ and $|M_+(t)|$. The sign factors can be recovered in advance by the polynomial gcds with $M$, normalised to primitive representatives. This does not require integer factorisation of $M(t)$.

In particular, an irreducible input polynomial gives no proper unit split at all. For a useful infinite family the polynomial sign factors must both be nonconstant. With a fixed polynomial family of positive leading coefficient, membership for large positive parameters can be inverted by binary search past the last turning point. This does not settle the cost of finding an appropriate family for an arbitrary supplied input.

## Screening the next conic

Before substituting an additional square, the proposed conic search has $x=(t^2-D)/(2K)$, $U=t$ and input numerator

$$
(t^2-D)^2-4K^2t.
$$

For a closed cycle with a polynomial square identity, check the sign partition first. With rational coefficients, clear fixed denominators, take the primitive part of the input, and exclude primes dividing the constants that were cleared. A useful split away from those primes requires a reducible quartic **over the parameter field of rational coefficients**. The square substitution in the five-row construction changes this test. Reducibility must be checked after any such substitution. A nonsquare polynomial that is a square only on a thin set of integer arguments (for example a Pell equation) need not admit a global $B$ and is outside this lemma.

Run `python3 check_sign_partition.py` for independent symbolic gcds, a control with an irreducible input and a check of the inverse on a complete interval of supplied integers. The check uses SymPy.
