# Falling-factorial jets for the unscaled half-window

The interval polynomial of the deterministic unscaled window gives a public, exact divisor construction. Its guaranteed information is precisely a trial-division size threshold. On balanced semiprimes every Hasse derivative below order $\Theta(\sqrt N)$ vanishes modulo the whole input, including for two adjacent windows with opposite target parities. This rules out bounded-order endpoint jets, resultants and polynomial gcds as a polynomial-bit evaluator. It leaves algorithms that act on the integer interval without collapsing it to low derivatives open.

## A public divisor from one falling factorial

Let $N$ be odd, put $M=(N-1)/2$, and form

$$
F_N(T)=\prod_{x=1}^{M}(T+1-x)
=T(T-1)\cdots(T-M+1)
=\sum_{d=0}^{M}h_dT^d
\quad\text{in }(\mathbb Z/N\mathbb Z)[T].
$$

Thus $h_d$ is a signed Stirling number of the first kind. For a prime $p\mid N$, exactly

$$
m_p=\#\{1\le x\le M:x\equiv1\pmod p\}
=\frac{N/p+1}{2}
$$

of the linear factors reduce to $T$ modulo $p$. Therefore

$$
F_N(T)\equiv T^{m_p}G_p(T)\pmod p,
\qquad G_p(0)\ne0.
$$

It follows that $h_d=0\pmod p$ for $d<m_p$, while $h_{m_p}\ne0\pmod p$.

Suppose $N$ has at least two distinct prime divisors and let $P$ be its largest prime divisor. The number $m_P$ is strictly smaller than every other $m_p$. Hence

$$
1<\gcd(h_{m_P},N)<N.
$$

The gcd excludes $P$ and contains every smaller distinct prime divisor. This is a deterministic construction from public $N$, works with repeated prime powers, and returns a verifiable proper divisor. Removing powers of two, using deterministic primality and exact perfect-power tests for leaves, and recursing gives complete factorization.

The construction does not have polynomial bit complexity. The index $m_P$ is unknown. A direct coefficient recurrence through degree $D$ takes $O(MD)$ arithmetic operations and $O(D)$ residues. Computing the complete polynomial with a fast subproduct tree takes $\widetilde O(M)$ ring operations and $\widetilde O(M\log N)$ bit operations, where $M=\Theta(N)$. On a balanced semiprime, the guaranteed split order is $(p+1)/2=\Theta(\sqrt N)$. On inputs such as $3^e5^f$, it can be $\Theta(N)$.

## Why the prefix is trial division in disguise

Let

$$
C_D=\gcd(N,h_0,h_1,\ldots,h_D).
$$

At the level of distinct prime divisors,

$$
p\mid C_D
\iff D<m_p
\iff p\le\left\lfloor\frac{M-1}{D}\right\rfloor.
$$

Consequently

$$
\operatorname{rad}(C_D)
=\gcd\!\left(\operatorname{rad}(N),
\operatorname{lcm}\left(1,2,\ldots,
\left\lfloor\frac{M-1}{D}\right\rfloor\right)\right).
$$

The monotone prefix content contains exactly the same guaranteed prime-size information as batched trial division. For $N=pq$ with $p<q<2p$, reaching the separating prefix requires $D=(p+1)/2$, while the equivalent trial bound is of order $q$. A fast prefix-content formula alone would therefore be a reformulation of the existing small-factor problem.

Individual coefficients above the first local multiplicity can have extra zeros. They do not change the worst-case conclusion below the first multiplicity because every coefficient there is zero modulo every prime factor.

## Counterexample to low endpoint jets

For a shifted half-window $I_a=\{a+1,\ldots,a+M\}$, put

$$P_a(X)=\prod_{x\in I_a}(X-x).$$

Modulo each prime divisor, a half-window contains many representatives of both $1$ and $-1$. If $p^e\mid N$ and $I_a$ contains $r$ values congruent to an evaluation point modulo $p$, every Hasse derivative of order $d\le r-e$ still vanishes modulo $p^e$. In particular, for a balanced square-free semiprime, all derivatives at $X=\pm1$ through order $(p-3)/2$ vanish modulo $N$, uniformly in the window start.

The control $N=11{,}009=101\cdot109$ makes the loss explicit. The adjacent starts 2,725 and 2,726 have mixed-root parities one and zero. Nevertheless, at both $X=1$ and $X=-1$, every Hasse derivative of both interval polynomials through order 49 is zero modulo $N$. The falling-factorial construction first exposes the divisor 101 at order 51.

Thus a resultant or polynomial gcd with $X^2-1$, together with any $\operatorname{poly}(\log N)$-order derivative jet, sees both local roots at every prime and loses their clipped CRT pairing. The derivative order required by this representation already grows as $\sqrt N$ on balanced inputs. The order itself has only $O(\log N)$ bits, so this is a representation barrier rather than a general time lower bound. Reopen this route only with an algorithm that computes a carefully selected high-order coefficient in polynomial bit time and proves a proper gcd for every relevant input, or with an invariant that preserves the integer pairing before taking local polynomial gcds.

## Verification

The checker verifies the coefficient theorem, the proper-divisor construction and the exact prefix-content identity on every odd input through 501 having at least two distinct prime divisors. This includes repeated prime powers. It separately checks the opposite-parity 11,009 windows and their common zero jet.

```sh
python experiments/polylog_factoring_2026_11_28/unscaled-window.py
```

This result is deterministic and general in correctness scope. Its implemented and proved evaluation costs are powers of $N$, so it does not improve the asymptotic factoring record.
