# Why the affine hardness proof does not specialize automatically

Exact arbitrary-affine root-window counting is #P-hard, but the existing proof does not establish hardness for either surviving restricted family. In the unscaled family the CRT weights are fixed idempotents. In the doubling-only family all local weights must lie on one diagonal powers-of-two orbit. These are genuine algebraic restrictions. A natural attempt to recover independently chosen weights by adding one prime component fails because that component contributes another independent sign to every root. The restricted evaluator targets therefore remain open.

This result is a boundary on the November 27 hardness theorem. It is not an efficient evaluator and it is not a proof that either restricted problem is easy.

## Canonical weights in the unscaled problem

Let

$$N=\prod_{i=1}^k q_i$$

with pairwise coprime odd prime powers. Put

$$e_i=\frac N{q_i}\left(\frac N{q_i}\right)^{-1}\pmod {q_i},$$

using the representative in $[0,N)$. The $e_i$ are the CRT idempotents, and every square root of one is

$$u_\epsilon=\sum_i\epsilon_i e_i\pmod N,
\qquad \epsilon_i\in\{-1,1\}.$$

Writing $a_i=(N/q_i)^{-1}\pmod {q_i}$ gives the normalized circular weight

$$\frac{e_i}{N}=\frac{a_i}{q_i}.$$

The numerator $a_i$ is fixed by all the other components of $N$. Also

$$\sum_i e_i\equiv1\pmod N.$$

The affine Subset Sum construction instead chooses arbitrary local units $v_i$ and terms

$$\theta_i=(N/q_i)v_i.$$

If $c=\sum_i\theta_i$, then $\theta_i\equiv c e_i\pmod N$. Thus that construction is precisely a public global scaling of the canonical idempotents. Setting the scale to one requires $c=1\pmod N$. There is no freedom to replace each $a_i$ independently.

Given the factorization, direct enumeration takes $2^k\operatorname{poly}(\log N)$ bit operations. Since the product of the first $k$ odd primes has bit length $\Theta(k\log k)$, this is at most $2^{O(n/\log n)}$ for $n=\log_2N$. This upper bound is subexponential in $n$ and still larger than polynomial. Without the factorization, the repository's bisection reduction makes the unscaled parity oracle sufficient for complete factoring.

## The diagonal orbit restriction for doubling

A scale $c$ from the affine construction can be reproduced by a doubling-only query exactly when there is one exponent $j$ satisfying

$$2^j\equiv c\pmod {q_i}\qquad\text{for every }i.$$

For each component, $c$ must first belong to $\langle2\rangle\subseteq(\mathbb Z/q_i\mathbb Z)^\times$. If $j_i$ is a local discrete logarithm and $o_i=\operatorname{ord}_{q_i}(2)$, the congruences

$$j\equiv j_i\pmod {o_i}$$

must be compatible. The generalized CRT criterion is

$$j_i\equiv j_h\pmod{\gcd(o_i,o_h)}$$

for every pair. This is one diagonal orbit, rather than the product of independent local orbits used in the affine reduction.

The checker tested 400 deterministic affine encodings with one through five components. The affine scale belonged to the diagonal powers-of-two orbit in 127 cases. Broken down by component count, the hits were 80, 39, 7, 1 and 0 out of 80. This is finite evidence about this construction, not a hardness or probability theorem. It shows that simply replacing the arbitrary scale by a suitable $2^j$ fails already on explicit small instances.

## Prime completion realizes the requested weights and adds a fatal sign

There is a useful near-reduction. Start with $Q=\prod_iq_i$ and desired unit numerators $v_i\pmod {q_i}$. Define $R\pmod Q$ by

$$R\equiv\bigl((Q/q_i)v_i\bigr)^{-1}\pmod {q_i}.$$

For any prime $P\equiv R\pmod Q$, the canonical idempotent for $q_i$ in $N=QP$ has normalized numerator $v_i/q_i$. This follows immediately from

$$((Q/q_i)P)v_i\equiv1\pmod {q_i}.$$

The bit length of the least such prime is polynomial by Linnik's theorem. Searching the progression up to that bound takes a power of $Q$, so it is not a polynomial-time uniform construction in $\log Q$. Under ERH, randomized polynomial-time prime construction in a prescribed progression is available. [Xylouris on Linnik's constant](https://arxiv.org/abs/0906.2749) · [ERH prime-generation use](https://www.cse.iitk.ac.in/users/ppk/research/publication/Journal/2013-04-18-Fast-integer-multiplication.pdf)

Even granting the prime, the modulus $QP$ has another CRT coordinate. Its roots are

$$\sum_i\epsilon_i e_i+\delta e_P,
\qquad \delta\in\{-1,1\}.$$

A translated interval therefore sees two shifted copies of the intended Subset Sum encoding. An unfiltered interval cannot select the sign $\delta$. The checker attempted the direct repair, translating the original half-window to the positive-$e_P$ cluster. It gives the following counterexamples.

| weights | target | completed count | intended cumulative count |
|---|---:|---:|---:|
| $[1]$ | 1 | 3 | 2 |
| $[1,2]$ | 0 | 3 | 1 |
| $[2,3]$ | 0 | 4 | 1 |
| $[1,2,4]$ | 0 | 7 | 1 |
| $[2,5,7]$ | 0 | 8 | 1 |

A congruence filter fixing the $P$-component would restore the parsimonious reduction, but that filter is absent from the unscaled root-window oracle. Recovering the wanted copy by many interval queries can require following a translation orbit whose length is a power of the numeric modulus. No polynomial query bound is established.

More precisely, moving a half-window boundary from the positive cluster to its contamination boundary translates the internal threshold by $2a/P$ modulo a half-period, where $a=Q^{-1}\pmod P$. After rescaling the half-period to the unit circle this is addition by $4a/P$. Its additive order is exactly $P$, since $P$ is odd and $a$ is a unit. The literal recurrence that removes one shifted copy by querying the next therefore closes only after $P$ oracle values. This rules out that direct de-aliasing repair in polynomial bit complexity. It is not a lower bound against a different representation of all translated values.

## Complexity classification and decision

The results support the following scope statements.

| Target | Current classification |
|---|---|
| Arbitrary affine exact count | #P-hard by the November 27 constant-query Turing reduction. |
| Unscaled half-window parity | Factoring-hard through deterministic $O(\log N)$ adaptive queries. Counting hardness remains open. |
| Doubling-only quarter bits | Sufficient for semiprimes with exactly two distinct prime divisors. The affine #P-hardness construction reaches only instances whose scale lies in the diagonal orbit. |
| Prime-completed unscaled encoding | Conditional polynomial-size construction, with an unconditional extra-sign alias that breaks parsimony. |

Keep both restricted families as evaluator targets. The unscaled half-window is still the smallest exact falsification test for a proposed public evaluator. The doubling-only target has additional diagonal-orbit structure and should not be rejected using arbitrary-affine hardness. A future hardness proof must encode choices directly into canonical idempotents or remove nuisance CRT signs using only unfiltered interval queries.

Run the checker from the repository root.

```sh
python experiments/polylog_factoring_2026_11_28/restricted_hardness.py
```
