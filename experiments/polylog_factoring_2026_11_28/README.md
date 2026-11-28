# Classical factoring research checkpoint, 28 November 2026

Classical polynomial-time factoring remains open. This checkpoint simplifies
the strongest general oracle reduction, corrects its complete-recursion cost,
and gives two new public divisor constructions with charged power-of-$N$
work. The main target is now a modular signed sum over lower Hensel rows rather
than an exact integer threshold count with an explicit quotient range.

## Current priority

For the randomized general-input reduction, one packed quadratic count modulo
$2N$ supplies the same decoder bit as the previous one-sided threshold on all
good upper digits. The independently derived row formula eliminates five
variables:

$$
C_s(a)=g\#\{0\le z\le(N-1)/2:z\equiv E_0+sS\pmod g\},
\qquad g=\gcd(a^2-c_0^2,N).
$$

One row costs polynomial time in $\log N$. Rows with $1<g<N$ already return a
verified divisor, rows with $g=1$ cancel, and rows with $g=N$ carry the hidden
frequency. The unresolved operation is the signed sum across a power-sized
lower interval, reduced modulo $2N$. On balanced square-free inputs a full
period has exactly $2p+2q-8=\Theta(\sqrt N)$ exceptional rows, so listing
them or building a product tree from individual leaves retains exponential
work in the bit length. [Modular residue reduction](modular-gap-residue.md) ·
[Hensel-row formula and product-tree control](hyperbola-recurrence.md)

The conditional factorization theorem covers arbitrary positive integers,
including repeated prime powers. Its corrected conservative ledger is
$O(Cn^4)$ residue queries per split round, $O(Cn^5)$ over complete recursion,
and $O(Cn^6)$ local bounded-precision work for the literal sampled-Fourier
implementation, where $n=\lceil\log_2(N+1)\rceil$ and $C=8192$ is fixed.
[Independent audit](gap-proof-audit.md)

An independent audit verified the modular algebra and the two-arc decoder on
98 odd moduli and 36 fresh packed counts. The smallest modulus justified by
the current worst-case error promise is
$N+2\lfloor N/4\rfloor+1$. Modulo $2N$ remains the simplest choice and is
minimal among multiples of $N$. [Modular audit](modular-gap-audit.md)

## New deterministic controls

For $M=(N-1)/2$, write

$$T(T-1)\cdots(T-M+1)=\sum_d h_dT^d.$$

If $P$ is the largest distinct prime divisor of an odd composite $N$, then
$m_P=(N/P+1)/2$ is the first degree surviving modulo $P$, and

$$1<\gcd(h_{m_P},N)<N.$$

This is a public deterministic divisor construction for every odd input with
at least two distinct primes, including repeated powers. Its index is unknown
and its implemented evaluation has power-of-$N$ cost. The gcd content of every
low-degree prefix is exactly a batched trial-division threshold. On
$N=11009$, adjacent half-windows with opposite parities have identical zero
Hasse jets at $X=\pm1$ through order 49. The first separating coefficient is
at order 51. This closes polylog-order endpoint jets and resultants while
leaving a fast selected high-order coefficient algorithm open.
[Falling-factorial proof and checks](unscaled-window.md)

The public symmetric product construction $a=c_0\pm k$ through
$k\le\lfloor\sqrt N\rfloor$ also factors every odd composite. It costs
$O(\sqrt N)$ leaves and serves as an all-input correctness control for the
row formula. Neither construction improves the established $N^{1/5+o(1)}$
deterministic record.

## Transform and hardness boundaries

* A two-dimensional Fourier completion used only the first modes to reach
  error below $N/2$ on every tested small half-box. Its first nontrivial mode
  is already $K_{N^2}(1,c^2)$, whose stationary points are the hidden mixed
  roots. The numerical compression therefore concentrates the factoring task
  rather than evaluating it. [Transform and literature audit](analytic-transform.md)
* The #P-hard arbitrary-affine construction does not specialize directly to
  unscaled windows or doubling-only scales. Canonical CRT idempotents couple
  the unscaled weights, while powers of two form one diagonal orbit. A
  prime-completion repair introduces an extra CRT sign whose literal removal
  takes an orbit of length equal to the added prime. [Restricted-hardness audit](restricted-hardness.md)
* Derivative-enriched cyclic folds of the central binomial coefficient are
  polynomial-bit computable. Both published collision inputs defeated all
  1,152 tested width/moment pairs, although their exact middle coefficients
  split. [Construction and counterexamples](direct-public-split.md)

## Reproduce

Run from the repository root.

```sh
python experiments/polylog_factoring_2026_11_28/check_modular_gap_residue.py
python experiments/polylog_factoring_2026_11_28/check_modular_gap_audit.py
python experiments/polylog_factoring_2026_11_28/hyperbola_recurrence.py
python experiments/polylog_factoring_2026_11_28/gap-proof-audit.py
python experiments/polylog_factoring_2026_11_28/unscaled-window.py
python experiments/polylog_factoring_2026_11_28/analytic_transform.py
python experiments/polylog_factoring_2026_11_28/restricted_hardness.py
python experiments/polylog_factoring_2026_11_28/direct-public-split.py
```

The proofs and reviews are AI-assisted internal results. The finite transform,
fold and orbit measurements are empirical. The oracle reductions are
conditional on an evaluator with the stated polynomial bit complexity.
