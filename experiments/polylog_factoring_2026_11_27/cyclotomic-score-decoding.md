# Factoring from correlation at small auxiliary primes

Let $n=pq$ for distinct primes, $L=\lceil\log_2(2n)\rceil$, and $0<\epsilon\le1$. At each prime $\ell\in[Y,2Y]$ coprime to $n$, set
$$
 D_\ell(j)=(2-2\cos(2\pi p j/\ell))(2-2\cos(2\pi q j/\ell)).
$$
This is the positive denominator recovered from a cyclotomic log measurement in the companion note. We ask for a real score $|B_\ell(j)|\le1$ accessible from the binary input and public indices. Put
$$
 C_\ell=\ell^{-1}\sum_{j\bmod\ell}B_\ell(j)(D_\ell(j)-4),\qquad
 W=\sum_\ell\log\ell .
$$
If $\sum_\ell |C_\ell|\log\ell\ge\epsilon W$ on this input at $Y=\lceil c L/\epsilon^2\rceil$ for a sufficiently large absolute $c$, deterministic postprocessing factors $n$ in bit time polynomial in $L,1/\epsilon$. The score is allowed to change its correlation sign between primes. There is no requirement to identify the individual reliable primes. Access to the score to absolute precision a sufficiently small multiple of $\epsilon$ suffices. With inverse-polynomial $\epsilon$ this would give a classical polynomial-bit-time algorithm if the score itself were available in that time on every input. The scale of the prime interval forms part of the hypothesis. [Original small-root measurements and precision](cyclotomic-small-roots.md)

## Fourier coefficients give weights for candidate residues

Let $m=(p+q)^2<K=n^2$ and $\widehat B_\ell(k)=\ell^{-1}\sum_j B_\ell(j)e(-kj/\ell)$. The expression $D_\ell(j)-4$ is the sum, with multiplicity, of four characters at $\pm p,\pm q$ with coefficients $-2$ and four at $\pm p\pm q$ with coefficients $+1$. This identity includes collisions and frequencies equal to zero. At least one of these eight frequencies has $|\widehat B_\ell(k)|\ge|C_\ell|/12$. Each possible $k$ contributes to at most three residue candidates for $m$:
$$
 (k+n/k)^2\bmod\ell\quad(k\ne0),\qquad k^2\bmod\ell,\qquad
 k^2+4n\bmod\ell .
$$
The three expressions cover a factor frequency, a sum, and a difference, respectively, including their negatives. Give a residue $r$ weight $w_{\ell,r}$ equal to the largest contributing magnitude (zero for an empty set). Then
$$
 w_{\ell,m\bmod\ell}\ge |C_\ell|/12,\qquad
 \sum_{r\bmod\ell}w_{\ell,r}^2\le3\sum_k|\widehat B_\ell(k)|^2\le3 .
$$
Thus one target accumulates weight even though collisions may hide which harmonic supplied it.

## An integer polynomial that vanishes at the message

This is a weighted CRT list-decoding argument. Goldreich, Ron and Sudan treat erroneous residues, and Guruswami, Sahai and Sudan use powers of polynomial ideals for weighted agreements. Here a single prime supplies weights on *multiple* residues. We give the construction to specify the required signal, precision and bit complexity. [Goldreich, Ron and Sudan](https://eccc.weizmann.ac.il/report/1998/062/) · [Guruswami, Sahai and Sudan, §3](https://people.csail.mit.edu/madhu/papers/2000/gss-conf.pdf)

Set $H=\lceil100/\epsilon\rceil$. Compute lower approximations to each weight with absolute error at most $1/H$ (clip lower bounds at zero), then round down $H$ times each lower approximation to an integer $t_{\ell,r}$. Hence $Hw_{\ell,r}-2\le t_{\ell,r}\le Hw_{\ell,r}$. Direct Fourier sums of the bounded scores need polynomially many operations in $\ell,H$ and $O(\log(\ell H))$ fractional bits with guard bits. A score oracle queried to error $1/(10H)$ leaves room for the numerical errors and the lower approximation. The correct message has guaranteed total multiplicity
$$
 \sum_\ell t_{\ell,m\bmod\ell}\log\ell\ \ge (H\epsilon/12-2)W\ \ge H\epsilon W/20 .
$$

Seek $P\in\mathbb Z[T]$ of degree at most $d$ which belongs to $(\ell,T-r)^{t_{\ell,r}}$ at every entry with positive multiplicity. If $m=r\bmod\ell$, evaluation at $m$ is divisible by $\ell^{t_{\ell,r}}$. Scale row coefficients by $1,K,\ldots,K^d$. There is a full-rank lattice of such rows with
$$
 \log\det\Lambda\le \tfrac{d(d+1)}2\log K+
 \sum_\ell\sum_r \tfrac{t_{\ell,r}(t_{\ell,r}+1)}2\log\ell
 \le \tfrac{d(d+1)}2\log K+3H^2W .
$$
Here is an explicit construction. At each prime keep a monic local polynomial $Q_{\ell,0}=1$ and a remaining multiplicity for every residue. At degree $j$, let $k_{\ell,j}$ be the maximum remaining multiplicity (zero for an empty block). To move to $j+1$ multiply $Q_{\ell,j}$ by $T-r$ at a residue achieving a positive maximum and decrease its count; multiply by $T$ when all counts vanish. Then $\ell^{k_{\ell,j}}Q_{\ell,j}$ belongs to every required local ideal power, since the number of previously inserted factors at $r$ plus $k_{\ell,j}$ dominates its original multiplicity. The successive positive maxima have total $\sum_r t_{\ell,r}(t_{\ell,r}+1)/2$: each decrement contributes the previous count. At degree $j$ take leading coefficient $b_j=\prod_\ell\ell^{k_{\ell,j}}$. Choose the lower coefficients by CRT so that the row polynomial equals $b_jQ_{\ell,j}$ modulo $\ell^{\max_r t_{\ell,r}}$ coefficientwise for every nonempty block. The triangular rows satisfy all the constraints and their scaled diagonal is $b_jK^j$. This gives the determinant bound even when the degree cuts short the sequence of decrements.

LLL returns a nonzero scaled row of Euclidean norm at most $2^{d/4}(\det\Lambda)^{1/(d+1)}$. For $0\le m<K$, Cauchy–Schwarz bounds $|P(m)|$ by $\sqrt{d+1}$ times this norm. Choose $d+1$ within a constant factor of $H\sqrt{W/\log(2K)}$, for example its ceiling, with minimum 2. We obtain
$$
 \log|P(m)|\le O\bigl(H\sqrt{W\log(2K)}+\log(2K)\bigr)
$$
if the value is nonzero. The log of its known divisor is at least $H\epsilon W/20$, larger than the upper bound when $W\ge c'\log(2K)/\epsilon^2$ for a sufficiently large absolute $c'$. Therefore $P(m)=0$. Enumerate integer roots using polynomial-time factoring over the rationals. At each nonnegative square $u$ test whether $u-4n$ is also a square and verify the resulting factors by multiplication. Other roots need no identification. [Lenstra, Lenstra and Lovász](https://doi.org/10.1007/BF01457454)

The prime number theorem gives $\sum_{Y\le\ell\le2Y}\log\ell\sim Y$; omitted divisors of $n$ cost at most $\log n$ (and a proper divisor discovered during enumeration already splits the input). Increase the absolute constant or handle finitely many small cases directly. With $Y=O(L/\epsilon^2)$, there are polynomially many weights, the degree is $O(\epsilon^{-2})$, each CRT modulus has $O(HW)$ bits in total, and the scaled entries have $O(HW+d\log K)$ bits using reduced coefficients. Constructing the basis, reducing it and factoring its polynomial all take polynomial bit time. No factor enters the decoder until the final verification.

## How far a score based on public residues can get

A quadratic additive chirp with nonzero quadratic coefficient has Fourier magnitudes $1/\sqrt\ell$ by the complete Gauss sum. The same upper bound applies to its real part. Thus $|C_\ell|\le12/\sqrt\ell$ for this class on **every** input. The needed scale is a constant times $\sqrt{L/Y}$.

There is also an all-input check for a score made from a common list of public integer frequencies, even when they depend on the full binary input. Suppose $B_\ell(j)=\sum_i b_i e(t_i j/\ell)$ with integer $t_i$, $\sum_i|b_i|\le1$, and $|t_i|\le n^a$ for fixed $a$. If an integer $t_i$ equals one of the eight target integers $\pm p,\pm q,\pm p\pm q$, try its absolute value as a factor, sum, or difference to recover the factors directly. Otherwise, a Fourier term can contribute at $\ell$ only when $\ell$ divides a nonzero difference $t_i-u$ with a target frequency $u$. The total log weight of those prime divisors is at most $\log|t_i-u|=O_a(L)$. Sum over $i$ with weights $|b_i|$ and over the eight targets with absolute coefficient sum 12. This gives $A=O_a(L/Y)$. At $Y=cL/\epsilon^2$ a sufficiently large $c$ depending on $a$ puts this below $\epsilon$. In particular, lifting a single guess such as $\lfloor\sqrt n\rfloor$ to every modulus cannot supply the required signal through accidental residue matches.

There is a stronger family bound covering arbitrary functions of public residue data. On independently uniform distinct primes $p,q\in[X,2X]$, suppose the *entire* score vector at $\ell$ can depend arbitrarily on the public scale $X$, on $\ell$, and on $n\bmod M_\ell$, where $M_\ell\le(\log X)^b$ is fixed before drawing the input. This includes arbitrary functions of $n\bmod\ell$ and of a fixed number of additional public small residues per vector. Let $Y$ grow with $X$, with $Y\le(\log X)^b$ and $Y\ge c_0\log X$, and let $A=W^{-1}\sum_\ell|C_\ell|\log\ell$. For every fixed positive integer $h$,
$$
 {\mathbb E} A^h\ll_{h,b}Y^{-h/2}.
$$
In particular the fraction of this family on which a given such score attains $A\ge c_1\sqrt{\log X/Y}$ is $O_{D,b,c_1}((\log X)^{-D})$ for any fixed $D$. A fixed polynomial-sized menu obeys the same conclusion after a union bound.

For the proof, first fix one prime $\ell$, condition on the product residue $R$, and take the first factor residue $u$ uniform on the units; the other is $R/u$. The two individual factor harmonics each have uniform residue. Each map $u\mapsto u\pm R/u$ has at most two preimages per value, since it gives a monic quadratic. Parseval now implies that the expectation of $|C_\ell|$ is at most $(8+4\sqrt{2})/\sqrt{\ell-1}$ for any fixed bounded score vector. In the $h$th power expansion, fix any tuple of orders, with $s$ distinct orders. Include all these primes and their $M_\ell$ in a common least common multiple $Q$. It is at most $(\log X)^{2bh}$. By Siegel–Walfisz, the two prime residues modulo $Q$ have joint law within any inverse log power in total variation of two independent uniform units. Conditioning on distinct primes changes the joint law by $O(\log X/X)$. In the uniform model, condition on the entire product modulo $Q$. All the score vectors are then fixed. The first factor is still a uniform unit modulo $Q$ and its residues at distinct orders are independent. Since $|C_\ell|\le12$, repeat appearances cost at most a constant depending on $h$. The term has expectation $O_h(Y^{-s/2})$ plus an arbitrarily small log-power error. With $k\asymp Y/\log Y$ available primes, such tuples contribute $O_h(k^{s-h}Y^{-s/2})$ to the normalized moment, using comparable log weights. This is $O_h(Y^{-h/2})$, and the total variation error is absorbed by taking its exponent large enough. Markov's inequality with $h\ge2D$ finishes. One can also fix the factors in reduced classes of any fixed modulus and omit primes dividing that modulus. [Prime-progressions input](https://doi.org/10.1112/S0010437X12000802)

**Different public information at every angle.** The same negligible success fraction holds if each entry $B_\ell(j)$ separately depends on $n$ modulo a potentially different predetermined $M_{\ell,j}\le(\log X)^b$. It even holds for a fixed-depth adaptive sequence of such modulus queries per entry. The entire table can use many more residues than a single small modulus can encode.

To prove this extension, use $A^2\le U=W^{-1}\sum_\ell C_\ell^2\log\ell$. Compare $\mathbb E U^h$ with a finite model in which $p,q$ are independent uniform units modulo the lcm of *all* orders and possible moduli. This lcm is only conceptual. Expand $U^h$, including the $2h$ angular averages in the definitions of $C_\ell$. Each individual summand after taking the angular averages' weights into account has a bounded integrand depending on the two primes modulo at most $O(h)$ polylogarithmic moduli, including the auxiliary orders. For adaptive queries, partition by the transcript of the fixed-depth queries; there are at most a fixed power of $\log X$ transcripts per term. On every transcript, Siegel–Walfisz compares the actual expectation with the ideal one to arbitrary inverse log powers on its common modulus. The normalized angular and prime weights sum to one, so the moment transfers with arbitrary inverse log-power error after increasing the exponent. All queried moduli have prime divisors smaller than $X$.

In the ideal model condition on the entire product. All score tables now become fixed, and $p$ is a uniform unit with independent projections at the distinct auxiliary primes. The earlier fiber bounds in **squared** mean give $\mathbb E(|C_\ell|^2\mid n)\le(8+4\sqrt2)^2/(\ell-1)$, by the triangle inequality in RMS and Parseval. Repeated appearances of one order cost only an $h$-dependent constant because $|C_\ell|\le12$. Hence tuples with $s$ distinct orders contribute $O_h(k^{s-h}Y^{-s})$ to the ideal $\mathbb E U^h$. Summing gives $O_h(Y^{-h}(\log Y)^{h-1})$. At the required scale, Markov gives $O_h((\log Y)^{h-1}/(\log X)^h)$, and $h$ can be chosen arbitrarily large. This explicitly avoids applying a prime-progressions theorem to the lcm of the whole table.

For example, the factor-free score $B_\ell(j)=(\lfloor nj/\ell\rfloor/n)$ is covered. If $r=nj\bmod\ell$ and $j\ne0$, multiplicativity gives $(\lfloor nj/\ell\rfloor/n)=(-\ell r/n)$. After querying $n\bmod\ell$, quadratic reciprocity determines this symbol from $n\bmod(8\ell r)$; the $j=0$ entry is zero. Thus the per-angle score uses at most two small residue queries even though all angles together may require a large common period. Banks and Shparlinski bound character sums along irrational Beatty sequences at prime conductors. The rational slope here gives an exact reduction to small residues, and the issue is correlation on semiprime inputs. [Banks and Shparlinski](https://intlpress.com/site/pub/files/_fulltext/journals/mrl/2006/0013/0004/MRL-2006-0013-0004-a004.pdf)

The repository previously applied weighted CRT decoding to a supplied order hint, investigated CRT decoding below the Johnson radius in a smooth-number search, and tested the coding bound on smooth product listings. The present construction operates within the usual lattice decoding range. Its extra input would be Fourier weight on a factor, sum or difference frequency across small primes. The local-residue estimate identifies a class of public inputs too weak to supply that weight. [Earlier order hint](factoring-with-an-order-hint.md) · [CRT search audit](../../notes/crtdecode_results.md) · [Product-listing audit](../../notes/pilist_results.md)

For the finite check the score generator was deliberately supplied a factor at 57 of 143 prime orders. Other main frequencies were chosen at random, and signs and weaker frequencies varied across the blocks. The decoder received only the score tables and $n=851$. Their mean absolute correlation was $0.68323$. An integer lattice with degree bound 28 returned a polynomial vanishing at 3600; its roots yielded $23\cdot37$. The quadratic control obeyed its flat-spectrum bound. The rational-floor identity was also checked exactly on 4,572 entries, including a 92-bit input. This tests the Fourier-to-lattice calculation on planted data. A score meeting the theorem's per-input hypothesis from $n$ alone remains unknown. [Reproduction script, requires python-flint](check_cyclotomic_score_decoding.py)
