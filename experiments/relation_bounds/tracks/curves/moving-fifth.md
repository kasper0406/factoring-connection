# Cancellation and counting with a moving fifth offset

**13 December 2026. Proposed unconditional results, for review.** We can
prove the [cancellation target (4)](fifth-prime.md#5-a-sufficient-cancellation-estimate-for-a-power-saving)
for most values of one of the two offsets outside the distinguished
triple. A separate elementary argument counts the actual minimal products
on average over a moving fifth offset. Neither argument rules out a
prescribed exceptional offset.

## Main counting result

Fix four distinct positive integers in a set $A$. Put $B=\sqrt X$,
$X\le N<2X$, $x=\lfloor\sqrt N\rfloor$ and $R_s=(x+s)^2-N$.
Let $W(u)$ count inputs with a square product on $A\cup\{u\}$ and
no nonempty proper square subproduct. Then, uniformly for $1\le H\le B$,

$$
\sum_{1\le u\le H,\ u\notin A} W(u)
\ \ll_A\ B^{o(1)}\big(B+(BH)^{7/8}\big). \tag{1}
$$

The implied constants may depend on the four fixed offsets. This
includes isolated dependencies and uses neither a conjecture on rational
points nor the earlier analytic concentration theorem.

For example, at $H=\lfloor X^{1/14}\rfloor$ the **mean** is at most
$X^{3/7+o(1)}$. For each fixed $\epsilon>0$ the fraction exceeding
$X^{3/7+\epsilon}$ is at most $X^{-\epsilon+o(1)}$.
At $H=\lfloor B^\theta\rfloor$ for any fixed $0<\theta\le1$ the mean
is at most $B^{o(1)}(B^{1-\theta}+B^{7/8-\theta/8})$.
The quantifiers matter. Even a single fixed offset could be exceptional
for every $X$. The [fifth-prime bound](fifth-prime.md) is stronger for
individual fixed supports.

## 1. Cancellation on average over a label

Fix $A=\{i,j,l,a\}$ with distinguished ordered triple $i,j,l$.
Use $0<\eta<1/100$, $J=\lfloor B^{7\eta}\rfloor$ and the widened band
$[D_-,D_+]=[B^{1/4-\eta},B^{1/4+\eta}]$. Write $S_{k,u}(t)$ for the
sum in the previous note with the fourth prime label $u$ varying.
Thus $P=p_jp_lp_a p_u$, all five primes including $q$ are distinct
in the band, $kP\equiv c=(j-i)(l-i)\pmod q$, and we sum
$\exp(2\pi\mathrm i t y_0/P)$ with

$$
q y_0\equiv j+l-i-s\pmod{p_s}\qquad(s=j,l,a,u).
$$

For any interval $I$ of at most $\lfloor D_-\rfloor$ consecutive
integers, we claim

$$
\sum_{u\in I\setminus A}
\left(\frac1J\sum_{k\le B^\eta}\sum_{1\le t<J}|S_{k,u}(t)|\right)^2
\ \le B^{2+10\eta+o(1)} . \tag{2}
$$

In particular the target with right hand side $B^{1-\eta}$ fails for
at most $B^{12\eta+o(1)}$ choices in the interval. This is a power
saving in the exceptional **fraction** if $|I|\ge B^{12\eta+\epsilon}$.
The estimate is about the indicated ordering. A moving label used
inside the distinguished triple would also move the congruence class
$c$ or the other residues. We do not infer (1) from (2).

### Proof by grouping equal frequencies

Write $d=p_u$ and $m=P/d$. For fixed $k,t$ the tuple domain is
independent of $u$. Its phase as a function of $u$ is a constant
of modulus one times $\exp(2\pi\mathrm i b u/d)$ with

$$
b\equiv-t(qm)^{-1}\pmod d .
$$

Indeed the CRT idempotent on $d$ is $m\bar m$ where $\bar m$ is
the inverse modulo $d$. Here $b\ne0$ since $t<J<d$.

For given $d,b,q$ the remaining product must satisfy

$$
m\equiv c(kd)^{-1}\pmod q,\qquad
m\equiv-t(qb)^{-1}\pmod d.
$$

Put $M=D_+^3$. There are at most $1+M/(dq)\ll M/(dq)$ possible
integers $m\le M$, since $dq\le D_+^2$. Each gives at most six
ordered triples. Summing over $q$ shows that the coefficient $C_{d,b}$
after grouping these phases has magnitude at most $B^{o(1)} M/d$.
This step uses **both** the product condition and the Fourier frequency.

For each $d$, extend the sum of squares to a full period. Orthogonality
gives

$$
\sum_{u\in I}\left|\sum_b C_{d,b} e^{2\pi\mathrm i bu/d}\right|^2
\le d\sum_b|C_{d,b}|^2\le B^{o(1)} M^2 .
$$

We can extend the labelled formula formally to coincident labels in
this calculation. The triangle inequality in $\ell^2(I)$ across $d$
costs at most $D_+$ in norm. Thus
$\|S_{k,\cdot}(t)\|_2\le B^{o(1)}D_+ M=B^{1+4\eta+o(1)}$.
Apply the triangle inequality again across $k,t$ and divide by $J$
to obtain (2). The bound takes absolute values across different $d$.
At a prescribed $u$ the period average giving orthogonality is missing.

For comparison, [Dartyge and Martin](https://arxiv.org/abs/1802.09090)
study exponential sums over normalised roots of reducible polynomial
congruences. Here the prime labels and the constraint $q\mid kP-c$
are retained. The proof above averages a coefficient of the CRT
residue itself.

## 2. Two counting facts

We use the [quadratic norm argument on page 3](../../relation-bounds.tex)
in two directions. An equation $av^2-bw^2=c$ with $abc\ne0$ and all
data and variables polynomially bounded in $B$ has $B^{o(1)}$ solutions.
Multiply by $a$. If $ab$ is square use divisors of $ac$.
Otherwise count integral ideals of norm $|ac|$ in the quadratic field,
at most $\tau(|ac|)$ by prime ideal factorisation. Generators of one
ideal differ by units. In an imaginary field there are boundedly many
units. In a real field both embeddings have polynomial upper and inverse
polynomial lower bounds by the nonzero norm. Absolute values of distinct
units up to sign are separated multiplicatively by at least the golden
ratio by the integral trace and norm. This costs $O(\log B)$ uniformly.

* **Fixed $u$, fixed $i\in A$ and $R_i=r$.** There are $B^{o(1)}$
  inputs. The other four rows are $r+(s-i)(2x+i+s)$. A shared root
  of two of these forms would give $r=(s-i)(v-i)$, which forces
  $R_i R_s R_v=r^2(2x+s+v)^2$ against minimality. The squarefree
  kernel of each form therefore divides $r$ times the product of its
  three nonzero determinants with the others, by reducing modulo
  each prime of odd valuation. Choose the kernels of two forms by
  divisor counting and eliminate $x$, obtaining a nonzero quadratic
  norm equation. This is the [fixed-row proof](five-row-concentration.md#1-removing-small-rows-and-large-square-parts).
  Its constants are uniform up to $u=B$ since the determinants still
  have polynomial size.
* **Fixed $N$ and $A$.** There are $B^{o(1)}$ admissible $u$. If $d$
  is the positive squarefree kernel of $\prod_{i\in A}R_i$, then
  $(x+u)^2-dv^2=N$. Apply the same norm argument. In particular we
  need no congruence involving $u$ to finish once $N$ is known.

## 3. Six internal edges recover the bucket

Use only the **fixed** exceptional primes dividing
$\Delta_A=2\prod_{i<j,\ i,j\in A}(j-i)$. For every label $s$ let
$K_s$ be the product of primes outside this set of odd valuation in
$R_s$. Such a prime divides at most two of the four fixed rows since
$(x+i)^2=N$ has at most two solutions modulo that prime and the fixed
offsets are distinct there. It may also divide the moving row. As the
total parity is even, it occurs to odd order in exactly two rows if
it occurs to odd order at all. Hence the ten products
$g_{st}=\gcd(K_s,K_t)$ on distinct unordered pairs are pairwise coprime
and $K_s=\prod_{t\ne s}g_{st}$.

Write $G=\prod_{\{j,l\}\subset A}g_{jl}$ for the product over the six
fixed pairs. Counting each internal edge twice gives

$$
\prod_{i\in A}K_i=G^2 K_u,\qquad K_u\le R_u\ll BH. \tag{3}
$$

Fix any $i\in A$ and $r=R_i$. For **every** fixed pair $j,l$,
including those through $i$,

$$
g_{jl}\mid r-(j-i)(l-i),\qquad 2x\equiv-j-l\pmod{g_{jl}}.
$$

These are the two [fifth-prime congruences](fifth-prime.md#1-two-congruences-only-one-of-which-we-count).
The first right hand side is nonzero by positivity for pairs through
$i$ and by minimality otherwise. Thus there are only $B^{o(1)}$
possible sextuples of internal products per $r$, **across all $u$**.
The second conditions fix $x$ modulo $G$ by CRT. This argument never
cancels a difference $u-j$ modulo a prime. Such a cancellation could
fail since $\Delta_A$ ignores the moving label.

In a dyadic block $D\le G<2D$, each $r$ therefore gives at most
$B^{o(1)}(1+B/D)$ pairs $(N,u)$ by recovering $N=(x+i)^2-r$ and
using the second counting fact. The first counting fact also gives
$B^{o(1)}H$ pairs. Use the smaller of the two estimates.

## 4. Summing small and large products

If $G\ge B$, fix any $i\in A$. There are $O_A(B)$ possible $r$,
so this whole range costs $B^{1+o(1)}$ by the CRT argument.

If $D\le G<2D$ and $G<B$, choose $i\in A$ with smallest $K_i$.
There are only four choices of index. By (3),

$$
K_i\ll (D^2 BH)^{1/4}.
$$

Write $r=bK_i v^2$ with $b\mid\operatorname{rad}(\Delta_A)$. Since
$r\ll_A B$ and the exceptional primes are fixed, the number of row
values is at most

$$
O_A\left(\sum_{n\ll (D^2 BH)^{1/4}}\sqrt{B/n}\right)
=O_A(B^{5/8}D^{1/4}H^{1/8}).
$$

Multiply by $B^{o(1)}\min(H,B/D)$ per value. The inequality
$D^{1/4}\min(H,B/D)\le B^{1/4}H^{3/4}$, splitting at $D=B/H$,
gives $(BH)^{7/8}B^{o(1)}$ per block. Summing the logarithmically
many blocks proves (1).

## Checks and unresolved step

[Exact controls](check_moving_fifth.py) · [Output](moving-fifth-checks.txt).
The first test reconstructs each Fourier slope by two independent
congruences. The second enumerates minimal products, including primes
that divide a moving offset difference, and checks (3) and all internal
congruences. The tests do not establish the asymptotic estimates.

For a prescribed fifth label, one possible next step is to bound
how often the reconstructed $x$ forces **that particular** value
through the remaining quadratic norm equation. The averaged bounds
would still be compatible with $B^{1-o(1)}$ witnesses at a single
label. No claim about general factoring time follows.
