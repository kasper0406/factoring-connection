# Audit of the modular gap residue

The residue reduction is algebraically correct and preserves the general randomized factoring scope. A residue modulo $2N$ is sufficient, while it is not the smallest possible public modulus. Put

$$
r=\lfloor N/4\rfloor,
\qquad m_*=N+2r+1.
$$

The residue modulo $m_*$ already separates the stationary and nonstationary cases for every integer error allowed by the proof. This is approximately $3N/2$ and has the same $O(\log N)$ bit length as $2N$. The modulus $2N$ remains the simplest formulation because the two possible stationary centres $N$ and $-N$ coincide.

## Packed-count algebra

For either polarity,

$$
K_\sigma=B+\sigma D_{\rm raw}.
$$

This identity is over the integers. For any public output modulus $m$, not only $2N$, the residue $\kappa=K_\sigma\bmod m$ gives

$$
\sigma(\kappa-B)-P
\equiv D_{\rm raw}-P
=D\pmod m.
$$

The polarity disappears because $\sigma^2=1$. The baseline $B=wN^2(N+1)/2$ is integral for odd $N$, and the public stationary correction $P$ is known exactly. The checker verifies this identity from explicit ten-coordinate point counts for both polarities.

## Exact minimum robust modulus

On a good digit, write

$$D=HN+E,qquad H\in\{-1,0,1\},qquad |E|\le r.$$

The label-zero residues form the radius-$r$ arc around zero. The label-one residues form the union of the radius-$r$ arcs around $N$ and $-N$. At $m=m_*$, the circular distance from zero to either stationary centre is

$$m_*-N=2r+1.$$

The arcs are therefore disjoint. Classification by membership in these public arcs recovers the bit $[H\ne0]$. At modulus $2N$, the two label-one centres coincide and the same argument specializes to the proposed decoder.

The value $m_*$ is minimal among all positive integer moduli for this worst-case error promise. For $m\le N$, the circular distance from $N$ to zero is at most $2r$, after separating the two congruence classes $N\equiv1,3\pmod4$. For $N<m\le N+2r$, that distance is $m-N\le2r$. In either range the zero and stationary radius-$r$ arcs intersect, so an allowed error produces the same residue with different labels. In particular, modulo $N$ maps the exact values $D=0$ and $D=N$ to the same residue. If the output modulus is required to be a multiple of $N$, $2N$ is consequently minimal.

This minimum concerns a decoder that uses only the promise $|E|\le N/4$. Extra arithmetic restrictions on the actual remainders could conceivably permit a smaller modulus for the special count family. The current proof and finite data establish no such restriction.

## Decoder and scope

With modulus $2N$, the proof-good digits lie within radius $N/4$ of zero or $N$. With modulus $m_*$, use centres $0,N,m_*-N$ and radius $r$. Digits outside these arcs may receive arbitrary answers. At most $N/32$ digits are outside the proof guarantee, so the constant Fourier coefficient at $2u$ and the verified gcd $\gcd(2u-2,N)$ survive exactly as in the comparison reduction.

The result is a randomized oracle reduction for complete factorization of arbitrary positive integers. It covers repeated odd prime powers and any number of distinct primes after the explicit even, primality and perfect-power branches. It supplies no evaluator for the modular count.

The charged ledger is:

* $O(Cn^4)$ residue queries per constant-success split round
* $O(Cn^5)$ residue queries over conservative complete recursion
* $O(Cn^5)$ local bounded-precision operations per split for the literal sampled-Fourier interval traversal
* $O(Cn^6)$ such local operations over the full factorization tree.

Here $n=\lceil\log_2(N+1)\rceil$ and $C=8192$ is fixed. Query construction, baselines, corrections, moduli and returned residues all have $O(n)$ bits. The last two costs can improve with a faster heavy-frequency implementation, while the published shared-pool implementation scans $O(n^3)$ samples at $O(n)$ tree nodes per trial.

## Checks

The checker exhaustively proves the minimum-modulus formula for every odd $N\le199$, verifies overlap counterexamples for every smaller modulus, and checks the modular identity from fresh explicit packed counts for both polarities.

```sh
python experiments/polylog_factoring_2026_11_28/check_modular_gap_audit.py
```

The modular residue is a cleaner native target than the ordered gap comparison because ring algorithms can preserve it without approximating a large baseline. Its evaluator remains the decisive missing step.
