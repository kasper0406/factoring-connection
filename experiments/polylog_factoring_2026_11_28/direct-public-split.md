# Derivative-enriched cyclic folds still lose the central split

The central-binomial route has an exact divisor at one public index on every balanced semiprime. A natural way to enrich the failed cyclic folds is to retain derivatives in the quotient parameter. This gives a genuinely polynomial-bit family of public readouts, including polynomial weights on every aliased coefficient. It sometimes returns a factor. The two published collision inputs remain units for every width through 128 and every even centered moment through degree eight. Odd centered moments vanish identically. The construction therefore does not supply a uniform factoring algorithm.

## Exact target

Let $N=pq$ with odd primes $p<q<2p$ and put $B=\lfloor\sqrt N\rfloor$. The established valuation argument gives

$$
\gcd\left(\binom{2B}{B},N\right)=q.
$$

This is a balanced-semiprime statement. The coefficient itself has $\Theta(B)$ bits, and the missing operation is its residue modulo the unfactored $N$. [Earlier proof and linear-width barriers](../../notes/direct_split_poly.md)

## A public weighted-fold construction

Fix a width $d$ and write $B=r_0+d k_0$, with $0\le r_0<d$. Define

$$
M_{d,j}=\sum_{\substack{0\le i\le2B\\i\equiv r_0\pmod d}}
\left(\frac{i-r_0}{d}-k_0\right)^j\binom{2B}{i}\pmod N.
$$

The case $j=0$ is the earlier unweighted middle-position fold. All moments through degree $R$ can be computed from public $N,d,R$ by binary powering in

$$
(\mathbb Z/N\mathbb Z)[x,y]/(x^d-(1+y),y^{R+1}).
$$

If

$$
[x^{r_0}](1+x)^{2B}=\sum_{a=0}^R A_a y^a+O(y^{R+1}),
$$

then

$$
A_a=\sum_{i\equiv r_0\ (d)}\binom{k}{a}\binom{2B}{i},
\qquad k=(i-r_0)/d.
$$

Every polynomial $(k-k_0)^j$ has the Newton expansion

$$
(k-k_0)^j=\sum_{a=0}^j
\Delta^a[(t-k_0)^j]_{t=0}\binom{k}{a}.
$$

This recovers $M_{d,j}$ without listing the binomial coefficients. A proper value of $\gcd(M_{d,j},N)$ is immediately verified by exact division.

With naive dense multiplication, one width costs

$$
O(d^2R^2\log B)
$$

modular multiplications and $O(dR)$ residues of memory. Trying every $d\le D$ costs $O(D^3R^2\log N)$ modular multiplications plus $O(DR)$ gcds. All residues and exponents have $O(\log N)$ bits. Thus $D,R=\operatorname{poly}(\log N)$ gives a uniform polynomial-bit public algorithm for this family of sketches. This cost includes initialization, every failed width, every moment and final gcd verification.

## Structural cancellation

The residue class $i\equiv B\pmod d$ is preserved by $i\mapsto2B-i$. The two coefficients are equal, while their centered quotient coordinates have opposite signs. Consequently

$$
M_{d,j}=0\pmod N
$$

for every odd $j$. These readouts always give gcd $N$. Derivative depth adds only the even moments as possible splitters.

## Counterexamples and measurements

The checker independently compares the quotient-algebra computation with direct exact binomial expansion. It passed 52 algebra comparisons, including degree eight on both collision inputs. It then tested all $128\times9=1{,}152$ pairs $(d,j)$ with $1\le d\le128$ and $0\le j\le8$ on each input.

| $N$ | factors | $B$ | proper weighted-fold gcds | exact middle gcd |
|---:|---:|---:|---:|---:|
| 471,311 | $503\cdot937$ | 686 | 0 of 1,152 | 937 |
| 1,893,893 | $1009\cdot1877$ | 1,376 | 0 of 1,152 | 1,877 |

On 80 fresh balanced prime pairs with $p<q<2p$, widths through 16 and moments through degree four produced a proper divisor on 19 inputs. The exact middle coefficient split all 80. On eleven small odd composites containing repeated powers and up to four distinct primes, the same sketches happened to split all eleven. That last figure is empirical and supplies no general-input theorem.

```sh
python experiments/polylog_factoring_2026_11_28/direct-public-split.py
```

## Decision

Derivative-enriched cyclic folds are efficiently computable and stronger than the previously tested unweighted folds. They still discard the guaranteed local zero pattern of the exact middle coefficient. The two collision inputs reject every individual gcd in a substantially larger fixed family, including all even polynomial weights through degree eight. This is a finite counterexample rather than an asymptotic lower bound for growing input-dependent $d$ and $R$, or for nonlinear combinations of several moments.

A future central-binomial proposal should supply a proof that its chosen growing widths or combined moments preserve the $q$-zero and the $p$-unit. Increasing a fixed derivative cap is not supported by these controls. For uniform general factoring, the construction also needs a reduction beyond the balanced promise.
