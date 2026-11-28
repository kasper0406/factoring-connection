# Fourier completion of the clipped modular hyperbola

The strongest general reduction asks for a one-sided additive gap below
$N/2$ in a count modulo $M=N^2$. Standard modular-hyperbola discrepancy
estimates naturally stop at $M^{1/2+o(1)}=N^{1+o(1)}$. A direct low-frequency
completion can approximate half-window controls much more accurately in small
experiments, but its very first nontrivial coefficient is a square-modulus
Kloosterman sum whose stationary points are the hidden mixed roots. The
transform therefore compresses the sharp interval boundary while concentrating
the factoring information in the retained modes. It does not supply a
classical polynomial-bit evaluator.

## Exact completion

Let $I,J$ be cyclic intervals modulo $M$, let $a$ be a unit and put

$$
C_a(I,J)=\#\{(x,y)\in I\times J:xy\equiv a\pmod M\}.
$$

With

$$
F_I(h)=\sum_{u\in I}e_M(-hu),\qquad
K_M(h,k)=\sum_{x\in(\mathbb Z/M)^\times}e_M(hx+kx^{-1}),
$$

two-dimensional Fourier inversion gives the exact identity

$$
C_a(I,J)=\frac1{M^2}\sum_{h,k\bmod M}
F_I(h)F_J(k)K_M(h,ak).
$$

Keeping only $|h|,|k|\le H$ is exactly the low-pass construction implemented
in `analytic_transform.py`. Computing it from the inversion graph costs
$\Theta(M)$ modular inversions after $\Theta(M)$ mask work. Computing it from
the displayed formula needs $O(H^2)$ Kloosterman values, with $O(\log M)$-bit
frequencies. Either implementation has polynomial-size integers. Neither is a
polynomial-bit algorithm unless the selected Kloosterman values have a new
evaluator.

For an interval, $|F_I(h)|\le\min(|I|,M/(2|h|))$. Combining this with the
pointwise Weil bound by absolute values gives the familiar
$M^{1/2+o(1)}$ discrepancy scale. For a square truncation, the discarded
coefficient mass contains cross terms of size

$$
M^{1/2+o(1)}\log H\log(M/H).
$$

Thus the standard absolute-value argument requires $H$ of order $M$ before it
can certify an error below a fixed multiple of $\sqrt M$. Cancellation among
different Kloosterman frequencies could improve this conclusion. No cited
pointwise or mean-value theorem supplies that cancellation for one fixed
composite square modulus and the prescribed public intervals.

## The first retained mode is already the hidden-root sum

In the reduction, $a=c^2$ is a public square and $M=N^2$. The low-pass term
with $(h,k)=(1,1)$ contains

$$
K_{N^2}(1,c^2)
=N\sum_{r^2\equiv c^2\bmod N^2}e_{N^2}(2r).
$$

The repository gives an elementary stationary-block proof of this formula.
The two public lifts $r=\pm c$ can be removed. The other lifts are the mixed
CRT pair. Varying the upper base-$N$ digit of $c$ makes their remaining term a
sinusoid at a nontrivial square root of unity, from which a gcd gives a proper
divisor. Consequently an accurate public evaluator for this first mode already
solves the original factoring target. The low-pass completion is a valid
reduction to a few analytic coefficients, but it is circular as an evaluator.
[Square-modulus stationary proof](../polylog_factoring_2026_11_27/square-kloosterman.md)

This also explains why smoothing the boundary does not remove the difficult
information. A half-interval has a large first harmonic, and that harmonic is
exactly where the mixed-root signal appears. Dropping the first mode loses the
decoder. Retaining it invokes a factoring-equivalent Kloosterman value.

## Finite experiment

The checker forms exact translated half-by-half boxes on $xy\equiv1\pmod{N^2}$,
low-pass filters both interval masks and evaluates the filtered inner product
on the inverse graph. It exhausts every pair of starts for
$N=9,15,21,25$, including repeated prime powers. It uses 73 evenly spaced
starts for $N=35$. The full spectrum reproduces every count to numerical
precision.

| $N$ | modulus | starts | worst error at $H=1$ | target $N/2$ |
|---:|---:|---:|---:|---:|
| 9 | 81 | 81 | 3.135026 | 4.5 |
| 15 | 225 | 225 | 4.683413 | 7.5 |
| 21 | 441 | 441 | 7.229424 | 10.5 |
| 25 | 625 | 625 | 10.536738 | 12.5 |
| 35 | 1,225 | 73 | 6.594724 | 17.5 |

This is empirical evidence that the geometric approximation may need very few
modes on these controls. It is also a counterexample to the hope that few modes
are automatically easy. Even $H=1$ includes the stationary hidden-root sum.
The experiment supplies no asymptotic error theorem, and the $N=35$ starts are
sampled.

Run from the repository root.

```sh
python experiments/polylog_factoring_2026_11_28/analytic_transform.py
```

## Literature boundary

Shparlinski's Theorem 13 counts $xy\equiv a\pmod m$ in an $x$ interval and
equal-length, $x$-dependent $y$ intervals with error
$O(m^{1/2+o(1)})$. At $m=N^2$ this is $N^{1+o(1)}$. The reduction needs a
certified gap below $N/2$, so the theorem reaches the correct exponent while
missing the required constant and subpolynomial factor. Applying it separately
to the many selector slices only enlarges the error.
[Shparlinski, *Modular Hyperbolas*](https://arxiv.org/abs/1103.2879)

Chan and Shparlinski obtain the classical prime-modulus box formula with error
$O(p^{1/2}\log^2p)$ and stronger concentration upper bounds for short boxes.
Those results concern prime moduli and distribution bounds. They do not
evaluate the signed contrast for a fixed unknown-factor square modulus.
[Chan and Shparlinski 2010](https://doi.org/10.4064/aa142-1-5)

Semenova's 2022 bounds improve estimates for short weighted incomplete
Kloosterman sums modulo a prime. Browning and Haynes use mean values of
incomplete sums for short-interval solubility. Both are estimates rather than
algorithms returning a fixed-modulus count at additive error below
$\sqrt M/2$.
[Semenova 2022](https://doi.org/10.1070/IM9168) ·
[Browning and Haynes 2013](https://doi.org/10.1142/S1793042112501448)

The 2025 discrepancy result of Blomer, Risager and Shparlinski gains from a
triple sum while averaging the modulus over $c\le X$. The factoring reduction
has one prescribed modulus $N^2$, so this averaging is unavailable without a
new transfer argument.
[Blomer, Risager and Shparlinski 2025](https://doi.org/10.1112/jlms.70291)

Barvinok and Woods compute short rational generating functions for projections
of integer points in fixed-dimensional rational polytopes. The equation
$xv=c_s^2+r+N^2q$ is quadratic and is not a projection constraint from their
theorem. Encoding its multiplication table by linear inequalities uses a
number of bits or facets growing with $\log N$ and gives no fixed-dimensional
polytope construction.
[Barvinok and Woods](https://arxiv.org/abs/math/0211146)

Bruin's quantum work gives a polynomial-$\log q$ state containing all finite
field Kloosterman sums and a single-value algorithm quasi-linear in $\sqrt q$.
It does not yield a classical evaluator, and the state does not expose all
coefficients as classical output.
[Bruin 2018](https://arxiv.org/abs/1807.03600)

## Decision

Do not pursue ordinary Fourier completion by bounding every discarded mode
separately. The proof budget stalls at the exact additive scale required by
the decoder. Do not treat a constant-mode numerical approximation as a cheap
algorithm, because its first mode is factoring-equivalent on the square
modulus.

A viable reopening condition is a classical algorithm that evaluates the
specific **signed combination** of first Kloosterman modes without evaluating
an individual hidden-root sum, together with a uniform tail bound below
$N/2$. A theorem averaged over public upper digits could also suffice if it
gives the repository decoder's RMS guarantee and charges every modulus and
frequency used. Existing fixed-modulus pointwise bounds and averages over
unrelated moduli do not meet either condition.
