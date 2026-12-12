# One hidden bit per fixed-width digit

**Unconditional extension of the [two-bit argument](dispersed-masks.md).** Allow adaptive exposure of all but one bit in each aligned group of $g$ bits, for **any fixed** $g\ge 2$. The group and bit chosen at each step may depend on all answers so far. Fewer queries can always be refined to this situation. Keep the same size, coefficient and distinctness hypotheses, now with full aligned blocks of length $2^{gn}=X^{\beta+o(1)}$. If $h\ge g$ is a fixed integer as chosen below, the exceptional fraction on each leaf is at most

$$
\mathcal L^{c-\beta/(8hc)+o(1)}.
$$

In particular for triples one can take $h=5$, giving $c<1/\sqrt{80}$ with the square-root bucket disclosed. The preceding argument for pairs gives a better constant for that case. No preprint is used.

## Replacing the fourth moment

On each full leaf the random part is a sum of independent fair bits with weights $2^{gj+a_j}$, where $0\le a_j<g$. Let $Q=2^s\ge2$ and $b=\lfloor 2s/g\rfloor$. For $Q\le R=2^{gn/(4h)}$ we can use $2h$ separate blocks of $b$ digits each. The finitely many $Q$ with $b=0$ cost a constant. After removing the place shift, each block has characteristic function $G$ supported in frequencies below $Q^2$.

Let $p_h(d)$ be the largest residue probability modulo $2^d$ of the difference of two sums of $h$ fair bits. Choose $h\ge g$ so that for $1\le d\le 2g-1$,

$$
p_h(d)\le (3/2)2^{-d}.
$$

Such a fixed choice exists. Finite Fourier inversion gives the upper bound $2^{-d}\sum_{a=0}^{2^d-1}\cos^{2h}(\pi a/2^d)$, whose nonconstant terms tend to zero. This single choice covers every gap between consecutive free bits within the block.

The integral of $|G|^{2h}$ counts, with probability weights, equality of two independent sums of $h$ block values. Given the existing carry, proceeding to the next free bit with gap $d$ requires a specified residue of the current signed bit sum modulo $2^d$. The gaps telescope to at least $gb-2g+1$. Ignore the last cancellation condition to get

$$
\int |G|^{2h}\ll_g (3/2)^b\,2^{-gb}
\ll_g Q^{-2+\gamma},\qquad \gamma=2\log_2(3/2)/g<1 .
$$

Apply the [separated fraction estimate](dispersed-masks.md#leaf-structure-and-odd-moduli) to $G^h$, whose frequencies are below $hQ^2$ (the derivative bound changes by a constant depending on $h$). Shifts permute numerators at odd moduli. Hölder with all $2h$ exponents equal to $2h$ thus gives $\sum_{Q\le q<2Q,\ q\ {\rm odd}} F(q)\ll_{g,h} Q^\gamma$. This is precisely the strict saving below exponent one required by the divisor sum.

**Sharper choice for triples.** Use $g=3,h=5$ without the uniform residue condition above. The signed bit sum has probabilities $\binom{10}{5+j}/1024$ for $-5\le j\le 5$. Thus $p_5(1)=1/2$, $p_5(2)=272/1024$ and $p_5(d)=252/1024$ for $d\ge3$. Two consecutive gaps sum to at least four. Their two probabilities have product at most $126/1024<1/8$, including the worst case of a unit gap. Pair the $b-1$ gaps consecutively, ignoring any unpaired one. Then $\int |G|^{10}\ll(126/1024)^{b/2}\ll Q^{-1-\delta}$ for $\delta=\log_2(1024/126)/3-1>0$. This gives the required saving with ten blocks.

## Completing the count and locating a failure

Each leaf has $H=2^n$ points and at most $3^n$ signed differences. With the new $R$, the [small-kernel pair count](dispersed-masks.md#counting-the-failures) still saves a fixed power since $3\cdot 2^{g/(4h)}<4$. For a prime above $Y$, freeze all but the lowest $\lfloor\log_{2^g}Y\rfloor$ digits, giving fraction $O(Y^{-1/g})$ per prime. In the remaining case use exactly the odd squarefree divisor selection and weighted Fourier sum there. Its saving is $\alpha\log(R/Y)=(\beta/(8hc)+o(1))L$. This proves the claimed bound after summing over rows. The square-root bucket application rounds the block length down to a power of $2^g$ and has the same negligible boundary loss.

Fixed $g$ is essential to these estimates. At the opposite end there is an actual obstruction to **any** exclusion theorem of this form. If a transcript leaves only $H\le\mathcal L^c$ possible integers $N_i\in[X,2X)$, choose the $H$ rows $(N_i+1)^2-4N$ in advance on that transcript, with coefficient bound $C>2$. Their ratios are distinct, all are positive for large $X$, and the matching row is always the square $(N-1)^2$. This extends the [singleton example](README.md) to a whole leaf while preserving square intercepts. For odd $N$ the two roots differ by 2 and sum to $2N$, so this guaranteed dependency only gives trivial gcds.

The open range includes masks with a fixed positive density of free bits but no fixed bound on the gaps. A test case is a periodic run of hidden bits followed by a run of exposed bits, both of growing equal length. Small moduli can see the individual runs while large ones span multiple runs.

[Integer moment checks](check_moments.py) · [Recorded output](moment-checks.txt)
