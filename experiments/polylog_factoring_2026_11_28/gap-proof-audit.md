# Independent audit of the general quadratic-gap factorer

The one-sided quadratic-gap reduction is correct on its promised oracle model. It gives Las Vegas polynomial-bit-time complete factorization of every positive integer if the public ten-coordinate threshold problem has a polynomial-bit evaluator. The proof covers repeated prime powers and arbitrarily many distinct prime divisors. The audit found an accounting omission rather than a correctness failure: the stated $O(Cn^4)$ comparison budget is per split. A conservative full-recursion ledger is $O(Cn^5)$ oracle comparisons, and the reference sampled-Fourier traversal performs $O(Cn^6)$ bounded-precision local arithmetic operations over the entire factorization tree.

Here $n=\lceil\log_2(N+1)\rceil$ and $C=8192$ is fixed. These bounds are deliberately loose. They establish polynomiality and do not provide a practical algorithm because the threshold evaluator remains open.

## Algebra and one-sided polarity

After $v=t-x$, the single nonlinear equation is

$$
xv=c_s^2+r+N^2q.
$$

For every assignment of the free coordinates, Euclidean division gives one residual $r$ and quotient $q$. The complement flag accepts $r=0$ in one selector cell and $1\le r<N^2$ in its complement, so no pair is lost and no multiplicity is introduced. The xor variable and affine-sign quotient are also unique. The packed count is therefore exactly

$$
K_\sigma=B+\sigma D_{\rm raw},\qquad
B=wN^2(N+1)/2.
$$

All coefficients, bounds, the count and the threshold have $O(n)$ bits. Although $c_1=c_0+Nj$ and $c_1^2$ may have size $N^4$, this still needs only $O(n)$ bits, and $|q|=O(N^2)$.

On a singleton trial the hidden stationary change has one sign for every upper digit where it is nonzero. This follows because the isolated affine sign and the reference half-interval membership are fixed. A uniformly random polarity agrees with that sign with probability one half. If $|R(j)|\le1/4$, the one-sided comparator is forced to output zero when the stationary bit is zero and one when it is one. Answers inside the promise gap can be adversarial. Their disagreements with the planted bit are confined to digits with $|R(j)|>1/4$.

## Probability chain

Trial division through

$$P=2^{18}C(n+1)$$

either returns a verified divisor or ensures every remaining prime divisor exceeds $P$. With $Q=2^{\omega(N)}$, the affine singleton lemma supplies a public dyadic width with probability at least $1/(8C)$. The nonstationary kernel bound gives

$$
\mathbb E\lVert R\rVert_2^2
\le \prod_{p\mid N}(1+5/p)-1
\le 10\omega(N)/P.
$$

The last inequality is valid because $5\omega(N)/P<1$. Markov's inequality makes the probability of $\lVert R\rVert_2^2>1/512$ smaller than $1/(16C)$. No independence from singleton isolation is needed. The intersection therefore has probability at least $1/(16C)$, and favorable polarity reduces this to at least $1/(32C)$.

On that event at most $1/32$ of the upper digits have $|R(j)|>1/4$. The ideal half-interval bit has a coefficient of magnitude $1/\pi+O(1/N)$ at $2u$. Changing $1/32$ of its values leaves a constant coefficient. A recovered frequency $k=2u$ gives the verified split

$$
1<\gcd(k-2,N)<N.
$$

The affine sign proof averages over all multipliers. This remains valid operationally. A sampled multiplier with a proper nontrivial gcd already finishes the split. The value zero, whose gcd is $N$, should simply be resampled. Conditional analysis of only unit multipliers is unnecessary.

## Fourier and recursion ledger

At a fixed constant spectral threshold, the shared shell-sampling pool contains $O(n^3)$ predictor pairs. This accounts for $O(n^2)$ squared sample magnitude and the $O(n)$ logarithm used to make every node of the predetermined $2N-1$ interval tree accurate. Each predictor value is one quadratic threshold comparison.

A constant multiple of $C$ trials at every one of $O(n)$ widths gives, per split,

* $O(Cn^4)$ oracle comparisons
* $O(Cn^5)$ local bounded-precision operations for the literal interval traversal, since $O(n)$ visited tree nodes each scan the shared pool
* $O(n^3)$ working storage when trials are processed sequentially.

A recursive factorization tree has at most $O(n)$ nodes. Using the same root bit length as a crude upper bound at every node gives

* $O(Cn^5)$ oracle comparisons
* $O(Cn^6)$ local bounded-precision operations
* $O(Cn^2)$ trial divisions, plus polynomial-time primality, perfect-power, gcd and exact-division work.

If one oracle comparison on an $m$-bit input costs $T(m)$, the conservative oracle time is $O(Cn^5T(n))$. All candidate divisors are checked, so failed randomized Fourier searches only cause a restart. This is a Las Vegas reduction with constant expected rounds per split.

Even factors are removed directly. An odd node with one distinct prime divisor is a prime power and is handled by primality and exact perfect-power tests. Every other odd node has a mixed square root of one. Its recovered gcd contains complete prime-power components, so recursion terminates with the complete factorization.

## Adversarial controls

The checker uses the least favorable answer inside every comparator gap. It verifies that every wrong output lies on a digit with $|R(j)|>1/4$, retains a factoring Fourier coefficient, and obtains a proper gcd on moduli with three and four distinct primes. It separately verifies eight packed counts for $N=105=3\cdot5\cdot7$ and exercises nonunit multiplier gcd exits. The small controls validate identities and transition handling. Their factors fall below the asymptotic preprocessing bound, so they do not validate the large-prime variance estimate empirically.

```sh
python experiments/polylog_factoring_2026_11_28/gap-proof-audit.py
```

## Verdict

The conditional general-factoring theorem survives. The exact scope is a randomized polynomial-time Turing reduction from complete integer factorization to the promised one-sided count comparison. The next mathematical blocker remains a native evaluator for that comparison. The roadmap should state the per-split and full-recursion costs separately and should treat the small finite tests as algebraic controls rather than evidence for the asymptotic probability bound.
