# Charging the KeyBreak descent to the starting pairs that reach it

**November 30 comparison.** Sulmone and Astra report a smaller coefficient in their November 29 preprint. A parameter adjustment to their algorithm gives $1.94313998$ under its premises. [Preprint comparison, proof and checker](../polylog_factoring_2026_11_30/two-timer-factoring.md)

**Result (proved as an implication of the cited preprints).** For one general binary integer $N$, under the Dirichlet GRH input of KeyBreak, the modified classical Las Vegas algorithm below has worst-case expected bit cost
$$
 L_N[1/3,\,7/5+4\sqrt{10}/9],\qquad 7/5+4\sqrt{10}/9=2.8054567\ldots .
$$
Keeping the paper's original numerical tests and final algebra gives the intermediate bound $L_N[1/3,57/20]$, with $57/20=2.85$, using the same small-factor fallback. KeyBreak states $2.97$, with $2.96645$ before rounding. Our previous bounded-recognition substitution gave $2.96403$. Standard GNFS has heuristic constant $(64/9)^{1/3}\simeq1.923$. The proof takes the cited results as inputs. Practical performance and an end-to-end implementation are **not yet tested**. [KeyBreak, §§7.3–7.4, Appendices G and H](https://crypto.sjtu.edu.cn/factoring.pdf) · [Previous substitution and comparisons](smooth-ratio-descent.md) · [Zhou's genus-two splitting and smoothness theorems](https://github.com/OctopusTide/hyperelliptic-curve-method/blob/main/paper/hyperelliptic_curve_method.pdf)

## Count the coordinates before charging the tree

Write $n=\lfloor\log_2 N\rfloor+1$, $D=\log N/\log\log N$, and $\Lambda=D^{1/3}\log\log N$. KeyBreak's program G draws an independent private $n$-bit integer $h$ for every row attempt. Out-of-range inputs are rejected. A proper gcd produces a factor. Otherwise it releases $R=h^2\bmod N$ and applies Gauss reduction to the lattice $u\equiv Rv\bmod N$. To launch any top descent the resulting nonzero unit coordinates must both be squarefree in absolute value and have all prime factors in $(Y_{\min},Y_0]$. The paper further caps the number of factors. We can omit that cap for an upper bound. Each coordinate is at most $X=\lceil\sqrt{2N}\rceil$. The number of row attempts in a single epoch is at most $R_{\rm shape}=L_N[1/3,7/5]$. [KeyBreak, (G.1), Lemma H.5 and (H.30), (H.35)](https://crypto.sjtu.edu.cn/factoring.pdf)

**Lemma (proved).** Let $S$ be the number of positive integers up to $X$ meeting those coordinate conditions. Then $S\le X\exp[(-9/40+o(1))\Lambda]$.

**Proof.** Values up to $Xe^{-\Lambda}$ already satisfy the count bound. Every remaining eligible value has at least
$$
 t=\left\lfloor\frac{\log(Xe^{-\Lambda})}{\log Y_0}\right\rfloor
   \sim k_0\sim (27/40)D^{1/3}
$$
distinct prime factors, because each factor is at most $Y_0$ and the value is squarefree. Here $\log Y_0\sim(\log N)/(2k_0)$ and $k_0\sim(9/10)(3/4)D^{1/3}$ by (G.1). Put $I=(Y_{\min},Y_0]$. Mertens' estimate gives $\sum_{p\in I}1/p=O(1)$ since $\log Y_{\min}/\log Y_0\longrightarrow127/128$. For $\omega_I(m)$ counting distinct prime factors in $I$,
$$
 \sum_{m\le X}\binom{\omega_I(m)}{t}
 =\sum_{p_1<\cdots<p_t\in I}\left\lfloor\frac X{p_1\cdots p_t}\right\rfloor
 \le \frac X{t!}\left(\sum_{p\in I}\frac1p\right)^t .
$$
Each remaining eligible integer contributes at least one. Stirling's estimate gives $t\log t=(9/40+o(1))\Lambda$. This proves the lemma. [Mertens' estimates, Theorem 3.4](https://dms.umontreal.ca/~koukoulo/documents/publications/primes.pdf)

For odd $N$, each unit square has exactly $2^{\omega(N)}$ roots, including when $N$ has repeated prime factors. A pair of unit coordinates determines at most the two public residues $\pm |u|/|v|\bmod N$ through its signs. Thus on an attempt, conditional on all earlier public data and on any chosen field,
$$
 \Pr(\text{top descent launched})\le 2S^2\,2^{\omega(N)}/2^n .
$$
This upper bound allows all admissible pairs, every shortest-vector tie and every bad field. It requires no independence between the two coordinates. The repository previously derived a related upper count for products in a band and identified the $2^{\omega(N)}$ obstruction for arbitrary inputs. [Previous shape-count analysis](../../notes/thmA_codex2_report.md) · [Previous obstruction, §3.2](../../notes/recurse_results.md)

## Cover arbitrary factorizations of the input

For complexity analysis split into cases at $W=2^{\lceil n^{2/3}\rceil}$. Race two verified splitting procedures in equal bit-operation shares on each current odd composite that is not a perfect power. The first runs program G with its original backup. The second runs Zhou's Las Vegas procedure for a proper divisor, whose expected time is $L_p[1/2,2]\operatorname{poly}(\log N)$ for the least prime $p$. The algorithm can run both without knowing $p$. For $p\le W$ the second bound is $\exp(O(n^{1/3}(\log n)^{1/2}))=L_N[1/3,0]$. For $p>W$, $\omega(N)\le \log N/\log W=O(n^{1/3})=o(\Lambda)$, so the per-attempt launch probability above is at most $\exp[(-9/20+o(1))\Lambda]$. The existing perfect-power and primality checks handle prime powers before the race. Each returned divisor is checked by exact division. [Zhou, main theorem](https://github.com/OctopusTide/hyperelliptic-curve-method/blob/main/paper/hyperelliptic_curve_method.pdf)

## Expected cost on the large-least-factor inputs

Pad the at-most $R_{\rm shape}$ attempts by zero work after stopping. Conditional expectation then bounds the expected number of launched shapes on every field by $L_N[1/3,7/5-9/20]=L_N[1/3,19/20]$. For each launch the entire possibly unsuccessful tree creates at most $2K(q_s M_c+1)^{j+2}=\exp(o(\Lambda))$ Search calls under (H.30). All quotas and all good-field and success probabilities from the source stay valid. We change the accounting for bad trees as well as good ones. The paper samples random blocks as needed and performs dense row work only on retention. In particular the formulas for $P_{\rm raw}$ and $Q_{\rm rec}$ still provide safe deterministic timeouts and confidence budgets without requiring the program to visit or allocate those positions. [KeyBreak, Lemma H.4, (H.30)–(H.35), Table 2](https://crypto.sjtu.edu.cn/factoring.pdf)

| Stage | Coefficient in expected cost with original recognition |
| --- | ---: |
| Initial coordinate tests, still charged on every attempt | $7/5+\sqrt{4489/2250}<2.813$ |
| Raw proposals, rational tests and gcds | $237/80-9/20=201/80=2.5125$ |
| Algebraic tests inside all trees | $62/25-9/20+\sqrt{76313/322500}<2.517$ |
| Probe enumeration and retained occurrence characters | $2$ and $49/20$ |
| Original final matrix, expanded products and exact field root | $57/20=2.85$ |

The decrement in the middle two rows comes from replacing the number of searches, with the same per-search caps. Conditional on any earlier epoch history, G has probability at least $1/512$ of a proper split on eligible, sufficiently large inputs by H.8. Sum the uniform conditional expected epoch costs against the geometric bound for reaching each epoch. No independence between an epoch's cost and its success is required. Ordinary pretests, small-input handling, exact primality and final division checks are inherited from the source. At most $2\lfloor\log_2N\rfloor-1$ verified factoring-tree nodes are needed. Interleaving doubles the faster procedure's cost at most up to constant scheduling overhead. This proves the $2.85$ statement.

## Lower the three final algebra charges

Retain the expanded representation and exact checks in H.7. Equation (H.35) gives the same coefficient $19/20$ for the matrix dimension $C$, retained occurrence count $A_{\rm occ}$ and coefficient bit-height bound $L$. The degrees are polynomial in $n$.

1. Compute a nonzero public binary dependence by rank-revealing elimination using Strassen multiplication. For every matrix rank this takes $O(C^{\log_2 7}\operatorname{polylog}C)$ bit operations on a bit-cost RAM. Matrix construction, writing and checking a dependence cost $O(C^2\operatorname{poly}(n))$. Column construction can use the retained sparse records, followed by a single dense allocation. The root-extraction proof applies to any nonempty public dependence. [Jeannerod, Pernet and Storjohann](https://arxiv.org/abs/1112.5717)
2. Use Karatsuba integer multiplication for the $A_{\rm occ}\operatorname{poly}(n)$ product steps in H.7, including the rational correction built from retained factorizations. Multiplication in the monic order uses $\operatorname{poly}(d)$ scalar operations. Reducing a product by the monic defining polynomial adds only $\operatorname{poly}(n,d)$ overhead in operand bit length, and H.7 bounds the height of the partial products. Thus this charge is at most $\operatorname{poly}(n,d)A_{\rm occ} L^{\log_2 3}$ up to logarithmic factors. Materializing or verifying the last product or rational root also fits. [KeyBreak, (E.17)–(E.19), (H.28)–(H.30)](https://crypto.sjtu.edu.cn/factoring.pdf)
3. In H.7 the cubic height dependence comes from factoring a squarefree rational polynomial. The shifted Trager resultant is monic of degree $2d$, with bit height $H=\operatorname{poly}(n,d)(1+L)$. Use the classical-arithmetic bound of van Hoeij and Novocin, Theorem 7, for integer polynomial factorization. With degree $m$ and at most $m$ local factors it is $\operatorname{poly}(m)(1+H)^2$ up to polylogarithmic factors. Its good-prime input can also be built within this bound. The nonzero discriminant has bit length $O(m(H+\log m))$. By Chebyshev's estimate some prime $p=O(m(H+\log m)+1)$ avoids it, with an absolute constant for sufficiently large inputs. Try successive primes, checking squarefreeness modulo each. Even scanning the $H$-bit coefficients at every proposal costs only $\operatorname{poly}(m)(1+H)^{2+o(1)}$. Factor modulo the selected prime once, for example by deterministic Berlekamp splitting in $p\operatorname{poly}(m,\log p)$ operations up to logarithmic bit overhead. The remaining resultants, gcds, inverse and exact squaring already have quadratic height cost in H.7. The prescribed exact square certificate and public-root condition still apply. [van Hoeij and Novocin, Theorem 7, complexity table](https://arxiv.org/abs/1002.0739) · [KeyBreak, Lemma H.7](https://crypto.sjtu.edu.cn/factoring.pdf)

These costs have coefficients at most $(19/20)\log_2 7$, $(19/20)(1+\log_2 3)$ and $2(19/20)$ respectively. All three are below $2.72$. With the original recognizer this already leaves $7/5+\sqrt{4489/2250}$ as the largest charge. Use the [verified bounded-recognition substitution](smooth-ratio-descent.md) to replace its $2.01$ by $2$, including its amplified confidence budget on each query. The new initial recognition coefficient is $7/5+(200/201)\sqrt{4489/2250}=7/5+4\sqrt{10}/9$. Every other charge is smaller. The dependence, root, and both splitters use only public information up to the prescribed unsealing. A different exact public square root therefore has the same conditional probability of splitting. The algorithm keeps the paper's deterministic final primality and product checks. The stated bound uses the standard classical bit-cost RAM model for the fast dense linear algebra.

**Remaining bottleneck.** This is an expected-time improvement at exponent $1/3$. The two initial coordinate tests at cutoff $Y_0$ now dominate, even with the upper bound on how rarely both pass. To improve their charge one needs an algorithm or an average-cost proof for screening the *first* coordinate, which precedes any known factorization of its partner. For exponent below $1/3$, even the current factor-base construction would have to change.

**Diagnostic (experimentally supported).** The companion checker enumerates every unit-square residue on six odd composite inputs, including repeated factors and up to five distinct primes. An independent shortest-vector enumeration on each residue is compared with the signed ratio superset, including the exact number of private roots. It checks the elementary moment inequality and all cost comparisons using integers and rational arithmetic. These finite counts exercise the upper-bound argument. The asymptotic analysis rests on the cited theorems. From the repository root run `python3 experiments/polylog_factoring_2026_11_29/check_shape_descent_cost.py`.
