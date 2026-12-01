# What information survives approximate elliptic trace evaluation?

Two unsigned measurements per curve suffice for the factoring reduction. Their values are constant on the two publicly distinguishable Jacobi classes of twists. Predicting even the sign of a signed reading on random Jacobi-positive twists solves quadratic residuosity for that modulus. A natural family of public character-sum estimators has exactly zero correlation with the signed target. The search did not produce a faster public algorithm to obtain the unsigned measurements.

A follow-up constructs a public Fourier projection with energy equal to one squared multiple and tests estimators based on sampling and nonlinear power substitutions. [Projected energy and tests](projected-trace-energy.md)

## An unsigned measurement that would suffice

Let $N=pq$ with $5\le p<q<2p$ and let $E$ have good reduction at both primes. Put $U=q a_p$, $V=p a_q$, where $a_s=s+1-\#E(\mathbb F_s)$. For a quadratic twist by a unit $d$, write $T_d$ for the weighted integer trace and $\chi_s$ for the local Legendre character. Then

$$
T_d=U\chi_p(d)+V\chi_q(d),\qquad
T_d^2=U^2+V^2+2UV\left(\frac dN\right).
$$

Here $T_1$ equals the centered representative of the earlier elliptic sum when $p>64$. The **absolute** trace takes the value $h_+=|U+V|$ on Jacobi-positive units and $h_-=|U-V|$ on Jacobi-negative units. Hence

$$
\{h_++h_-,\, |h_+-h_-|\}=\{2|U|,2|V|\}.
$$

Errors of at most $\Delta$ in each $h$ cost at most $2\Delta$ in either output, even when the magnitudes are equal or nearly equal. The integer targets are multiples of the corresponding hidden primes. A zero multiple alone carries no factor. This observation applies to any decoder for noisy multiples that checks alternative assignments. The companion report gives the quantitative multi-curve guarantees. Twisting as a factoring reduction has earlier precedents using exact composite point counts. The unsigned result here uses weighted Frobenius traces. [Companion decoder](joint-trace-precision.md) · [Construction of the weighted trace](exceptional-elliptic-sum.md) · [Dieulefait and Urroz](https://arxiv.org/abs/1911.11004)

There are two specific quantities on the magnitude side. Write $R=q^2a_p^2+p^2a_q^2$ and $P=a_pa_q$. Then $h_\pm^2=R\pm2NP$. The repository previously studied $P$ as the complete cubic Jacobi sum, or the index-$N$ coefficient of the weight-two newform attached to a fixed good rational elliptic curve. Even its exact value specifies only the difference of the two squared readings. The previously studied index-$N^2$ Hecke identity has weights $q,p$, whereas $R$ has weights $q^2,p^2$. Estimating both squared readings to error at most $\Delta^2$ suffices uniformly for magnitude error $\Delta$ by the square-root inequality after clamping negative estimates to zero. For $h_\pm>0$, error at most $\Delta h_\pm$ also suffices for that reading. In particular the admissible square error is larger on curves with both magnitudes of order $N^{3/4}$. [Earlier Jacobi and Hecke observations](../../notes/cuspcoef_results.md) · [Earlier two-index identity](../../notes/ecount_results.md)

## What a one-bit predictor would decide

Suppose $(a_p,a_q)\ne(0,0)$. Then $|U|\ne|V|$. Indeed, equality gives $p\mid a_p$ and $q\mid a_q$, and Hasse gives $|a_s|\le2\sqrt s<s$. The larger term determines the sign for every unit $d$. If $s$ is the dominant local character ($s=p$ when $|U|>|V|$, else $s=q$), then

$$
\operatorname{sgn}(T_d)\operatorname{sgn}(T_1)=\chi_s(d).
$$

On the positive-Jacobi subgroup the two local characters agree. Their common value is $+1$ on the square coset and $-1$ on the other coset. This gives an elementary reduction for a *fixed* modulus and curve. Suppose a signed-bit predictor has accuracy at least $1/2+\epsilon$ on uniformly random positive-Jacobi units, averaged also over its internal randomness. Let $m_0,m_1$ be its conditional means as a $\{\pm1\}$-valued output on the two equal-size cosets. Then $|m_0-m_1|\ge4\epsilon$. For any positive-Jacobi unit $y$, compare the average predictions on independently sampled $r^2$ and $y r^2$ for uniform units $r$. The population difference is zero for a square and has magnitude at least $4\epsilon$ otherwise. Estimating both means within $\epsilon/2$ and thresholding the absolute difference at $2\epsilon$ decides residuosity, without knowing the sign at the base curve. This takes $O(\epsilon^{-2}\log(1/\delta))$ samples for failure probability $\delta$, given a lower bound on the advantage. Unit sampling needs only a gcd. A factoring implication from a quadratic-residuosity decider remains open. [Goldwasser and Micali](https://doi.org/10.1016/0022-0000(84)90070-9)

For a fixed curve, a quadratic-residuosity oracle conversely simulates the full sign profile given two bits of advice. One is $\operatorname{sgn}(T_1)$. The other is $\chi_s(d_0)$ for one publicly chosen Jacobi-negative unit $d_0$. For any Jacobi-negative input $d$, the product $dd_0$ is positive-Jacobi, so the oracle gives $\chi_s(dd_0)$ and the second bit recovers $\chi_s(d)$. The advice may change with the curve. A related result by Corrigan-Gibbs and Wu studies full-domain hidden-prime Legendre bits on random inputs under the quadratic-residuosity assumption. Its pseudorandom-generator theorem uses a secret prime and random offsets. The reduction above follows directly for this specific elliptic sign, with no pseudorandomness assumption. [Corrigan-Gibbs and Wu, §§1,3](https://eprint.iacr.org/2024/1252)

## Testing the public Jacobi/Fourier route

Fix public $A$ coprime to $N$ and vary $B$ uniformly in $E_B:y^2=x^3+Ax+B$. Extend $a_s(B)=-\sum_{x\bmod s}\chi_s(B+x^3+Ax)$ to every $B$, including singular cubics, for the following averages. A point sample from the complete Jacobi sum is the cheap public observable $J_c(B)=\left(\frac{B+c}{N}\right)$ with $c=x^3+Ax$. Allow **any** fixed offsets $c_i$ and real weights $w_i$ chosen with access to $N,A$. Then $S(B)=\sum_i w_i J_{c_i}(B)$ satisfies

$$
\mathbb E[S\mid B\bmod p]=\mathbb E[S\mid B\bmod q]=0.
$$

This follows from CRT and the zero mean of a shifted Legendre character on the other prime field. The conclusion holds after averaging independently chosen sampling weights and offsets. Thus $S$ is orthogonal to every sum of a function of $B\bmod p$ and a function of $B\bmod q$. This includes the centered $R$ above, $T_1$, and either signed combination $T_1\pm T_d$ for a fixed twist. For a zero-mean target $H$ of this form,

$$
\mathbb E[(H-S)^2]=\mathbb E[H^2]+\mathbb E[S^2].
$$

In Fourier language, each lifted prime-field trace has nonconstant frequencies divisible by the complementary prime. A shifted primitive Jacobi character has only unit frequencies. Direct sampling or changing the summation weights preserves this disjointness. The complete sum itself gives $a_pa_q$ by CRT. Its contribution to the signed estimate still has zero covariance. The theorem concerns weights independent of $B$ and mean-square performance. It allows other uses of $B$, nonlinear combinations of sufficiently many samples, and estimates successful on a restricted set of inputs. [Prior complete-sum identity](../../notes/cuspcoef_results.md)

The exact size of the mean-square obstruction can be calculated without any equidistribution conjecture. For $s=p,q$ write $v_s=\mathbb E[a_s(B)^2]$. The first moment is zero. The identity $\sum_B\chi_s(B+c)\chi_s(B+e)=s-1$ for $c=e$, and $-1$ for $c\ne e$, gives $v_s=C-s$, with $C$ the number of pairs satisfying $x^3+Ax=y^3+Ay$. The diagonal contributes $s$. The conic $x^2+xy+y^2=-A$ contributes $s-\chi_s(-3)$, by summing its quadratic discriminant in $y$. The overlap is $1+\chi_s(-A/3)$. It follows that

$$
v_s=s-1-\chi_s(-3)-\chi_s(-A/3),\qquad
\mathbb E[T_1^2]=q^2v_p+p^2v_q.
$$

Every such linear estimator therefore has root-mean-square error at least $\Theta(N^{3/4})$ for $T_1$ on balanced moduli, and the same order for each of the two isolated signed terms. This averages over all $B$. The singular choices have density $O(1/p+1/q)$. For $A=3$ and $p\equiv q\equiv3\bmod4$, every $B$ is smooth, since singularity would require $B^2=-4$ in one of these prime fields. For context on vertical moments, see the character-sum computations in the cited literature. [Elliptic coefficient families](https://arxiv.org/abs/2103.03942)

### Could one family average replace the individual measurements?

Average over both $A,B\bmod N$, again including singular cubics via the same character sum. Over a prime field the two coordinates $x^3+Ax+B$ and $y^3+Ay+B$ are independent uniform residues for $x\ne y$, since the linear map on $(A,B)$ is invertible. The diagonal terms therefore give $\mathbb E_{A,B}[a_s^2]=s-1$. CRT yields two exact ensemble identities, with $D=p+q$,

$$
\mathbb E_{A,B}[T_1^2]=q^2(p-1)+p^2(q-1)=ND-D^2+2N,\qquad
\mathbb E_{A,B}[(a_pa_q)^2]=(p-1)(q-1)=\varphi(N).
$$

The first identity gives another sufficient target for an estimator that operates directly on the entire ensemble. An additive error below $N/4$ in this moment determines $D$ for sufficiently large balanced $N$, because consecutive candidate integers $D=O(\sqrt N)$ have moment values spaced by $N-2D-1>N/2$. Binary search over the balanced range and a quadratic equation recover the factors. This route needs relative accuracy of order $N^{-1/2}$ but needs only one aggregate. The identities alone give no public way to compute either average faster. In particular, replacing the target by the complete Jacobi product and taking its second moment asks for the ordinary totient. [Related one- and two-parameter moment calculations](https://arxiv.org/abs/2103.03942)

### A bound for a short nonlinear sample

Take $k$ fixed distinct offsets with pairwise unit differences and a real statistic $F\in[-1,1]$ that sees only the $k$ Jacobi samples. If two distinct offsets collide modulo exactly one prime, their difference already gives a factor by gcd. For any zero-mean function $h(B\bmod p)$ with $|h|\le1$,

$$
\big|\mathbb E[F h]\big|\ \le\
2^{k/2}(k-1)/\sqrt q+2k(1/p+1/q), \qquad k\ge1 .
$$

Expand the restriction of $F$ to $\{\pm1\}^k$ in Walsh characters. Parseval and Cauchy–Schwarz bound its coefficient $\ell^1$ norm by $2^{k/2}$. A nonempty product indexed by $I$ splits across $p,q$. The $q$ factor is the mean of $\chi_q(\prod_{i\in I}(B+c_i))$. The polynomial has distinct roots, so the character form of Weil's bound gives at most $(|I|-1)/\sqrt q$ in absolute value. The constant Walsh character gives zero against $h$. The multilinear extension stays within $[-1,1]$ on the entire cube. Restoring the arbitrary original outputs on zero coordinates changes the correlation by at most $2k(1/p+1/q)$. Interchanging the prime labels gives the second version. In particular this rules out constant correlation with a normalized centered local trace or its squared trace when $k\le(1-\eta)\log_2 p$ for fixed $\eta>0$. It leaves longer or adaptive nonlinear sampling open. [Weil](https://doi.org/10.1073/pnas.34.5.204) · [Related Legendre sequence bounds](https://eprint.iacr.org/2024/1252)

## Reproduction

Run the following from the repository root with standard Python.

    python experiments/polylog_factoring_2026_11_29/relaxed_trace_check.py

The script uses the public modulus for each weighted Jacobi candidate. It supplies the factors to generate point-counting validation labels. It exhausts the vertical family for $N=209,1247,5893,17653$, checks both local covariances and the exact variance, and recomputes actual twisted-curve point counts in all four local sign classes for examples with either dominant prime. At $N=17653,A=3$ all fibers are smooth. The zero estimator and the example weighted estimator have root-mean-square errors $2158.761$ and $2158.770$, respectively, and both covariances vanish exactly. [Reproducible checks](relaxed_trace_check.py)
