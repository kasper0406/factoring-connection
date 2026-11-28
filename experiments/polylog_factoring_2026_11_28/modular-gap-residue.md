# A count residue modulo $2N$ replaces the gap comparison

The general-input reduction does not need an ordered comparison of the packed
quadratic count. One residue modulo $2N$ contains the same useful bit on every
upper digit where the existing gap proof is valid. This converts the current
target from an exact threshold problem to a modular counting problem with an
$O(\log N)$-bit output. It remains a conditional reduction because no
polynomial-bit-time evaluator for the residue is known.

## Residue decoder

Retain the notation of [the packed count](../polylog_factoring_2026_11_27/single-quadratic-count.md).
For a public polarity $\sigma\in\{-1,1\}$, the number of integer points in the
ten-coordinate polytope is

$$K_\sigma=B+\sigma D_{\rm raw},
\qquad B=wN^2(N+1)/2.$$

Let $P$ be the public correction from the two stationary blocks
$x\equiv\pm c_0\pmod N$. The corrected contrast used by the Fourier decoder is
$D=D_{\rm raw}-P$. Given only

$$\kappa=K_\sigma\bmod 2N,$$

compute

$$\delta=\sigma(\kappa-B)-P\pmod {2N}.$$

This is exactly $D\bmod 2N$. On a good isolated trial the prior proof writes

$$D/N=H+R,$$

where $H\in\{-1,0,1\}$ is the isolated stationary half-window change. For all
but at most $N/32$ upper digits, $|R|\le1/4$. On those digits:

* if $H=0$, the circular distance from $\delta$ to $0$ modulo $2N$ is at most
  $N/4$.
* if $H=\pm1$, the circular distance from $\delta$ to $N$ modulo $2N$ is at
  most $N/4$.

The two arcs are disjoint. Classifying by the nearer centre therefore returns
the same half-window bit used by the gap comparator. Values outside both arcs
may be assigned arbitrarily. The previous sparse Fourier recovery, gcd
verification, trial probability and recursion apply unchanged.

## A lower-block normal form

Fix a selected lower input $r=x\bmod N$ and put

$$d_r=\gcd(r^2-c_0^2,N).$$

As the lift $x=r+Ny$ runs through $y\bmod N$, the upper digit of
$x+c_s^2/x\pmod {N^2}$ runs through one residue class modulo $d_r$, each
value with multiplicity $d_r$. If $h_s(r)$ is that class in
$[0,d_r)$, its contribution below $H=(N-1)/2$ is

$$C_s(r)=d_r\left(\left\lfloor\frac{H-h_s(r)}{d_r}\right\rfloor+1\right).$$

Because $N/d_r$ is odd, this is $(N+d_r)/2$ or $(N-d_r)/2$.
Consequently $C_1(r)-C_0(r)$ belongs to $\{0,\pm d_r\}$. Blocks with
$d_r=1$ cancel exactly, blocks with $1<d_r<N$ are partial-root boundary
crossings, and $d_r=N$ is a stationary root block. The desired residue is a
signed sum of these boundary crossings over the isolation interval. The
independent [row-recurrence derivation](hyperbola-recurrence.md) proves and
tests the full formula.

Visiting a partial block and computing $d_r$ already returns a proper divisor.
A literal scan still takes a power of $N$, while multiplying all
$r^2-c_0^2$ values together usually accumulates every prime factor and returns
the unhelpful gcd $N$. A polynomial evaluator must batch the signed boundary
crossings while retaining which local roots align at one integer
representative.

## Scope and cost

The oracle input remains one bounded rational polytope in ten integer
coordinates and one rank-two quadratic equation. Every coefficient, bound,
the modulus $2N$, the baseline and the correction has $O(\log N)$ bits. Each
sampled upper digit needs one residue query. The conservative ledger is
$O(Cn^4)$ residue queries per constant-success split round and $O(Cn^5)$ over
complete recursive factorization for
$n=\lceil\log_2(N+1)\rceil$ and the fixed $C=8192$. Even factors, primality,
perfect-power leaves, repeated odd prime powers and recursive splitting are
handled exactly as in the independently audited comparison reduction.

This is a randomized oracle reduction for general factoring. It is stronger
as an algorithmic target than a single output bit and weaker than an exact
integer count. Computing the residue by enumerating lower blocks, quotient
values, or points still costs a power of $N$. The arbitrary-affine
$\oplus$P-hardness result does not automatically apply to this promised
ten-coordinate family, but it warns that modular output alone is not enough.
A useful evaluator must exploit the reference/query cancellation and the
multiple-of-$N$ change in $c_s^2$.
[Independent modulus and scope audit](modular-gap-audit.md)

## Checks

The checker selects singleton mixed-root windows on square-free and repeated
prime-power inputs. It verifies every good upper digit against the hidden
stationary bit, checks the packed-count congruence for both polarities on fresh
coordinates, and confirms a proper divisor from the hidden Fourier frequency.

```sh
python experiments/polylog_factoring_2026_11_28/check_modular_gap_residue.py
```
