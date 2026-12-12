# Finding a fixed-degree polynomial curve and its hidden square

**12 December 2026. Proposed unconditional result under a structural promise.**
The [parabola decoder](discover-parabola.md) used a path of offsets.
Higher degrees allow branching. Two facts let us avoid searching this graph.
A deformation of the parametrisation has too many prescribed zeros to change
the image. Then, modulo each small prime, products with just one odd root
give a short list of possible roots even when we allow **every** offset.

**Follow-up.** The [five-row cubic construction](cubic-five.md) resolves the
existence question posed below for the double cover and tests the decoder
on a minimal five-row example.

## Statement

Fix $d\ge 3$. The only input is a positive integer $N$. Put
$x_0=\lfloor\sqrt N\rfloor$, $U_0=x_0^2-N$.
Assume the following objects exist, without supplying them to the algorithm.

* Polynomials $x,U\in\mathbb Q[t]$ with $\deg x=d$, $\deg U\le d$,
  $\mathbb Q(x,U)=\mathbb Q(t)$ and $(x(t_0),U(t_0))=(x_0,U_0)$ for rational $t_0$.
* A set $I$ of at least five distinct integers (or four if every row has
  degree $d$) of absolute value at most
  $H\ge2$. Write $M=x^2-U$, $R_i=U+2ix+i^2=(x+i)^2-M$.
  In $\mathbb Q[t]$ we have one of
  $$
  \prod_{i\in I}R_i=cQ^2,\qquad
  \prod_{i\in I}R_i=c(t-s)Q^2,
  $$
  with $Q\ne0$, $c\in\mathbb Q^\times$ and, in the second case, $s\in\mathbb Q$.
* At $t_0$ the product is a nonzero integer square $Y^2$. For
  $A=\prod_{i\in I}(x_0+i)$ we have $\gcd(2A,N)=1$ and
  $1<\gcd(A-Y,N)<N$.

There is a constant $C_d$ such that for $N>H^{C_d}$ a deterministic algorithm
finds a proper divisor in time polynomial in $\log N$ for fixed $d$.
There is **no additional bound on the number of rows**. The first two
hypotheses alone suffice to recover a parametrisation. Degree two is
covered [separately](discover-parabola.md). The argument below for bounding
lists of residues needs $d\ge3$.

The [one-place reduction](parameter-recovery.md#1-the-ambiguity-has-order-at-most-two)
explains this promise. Passing down from a polynomial lift either leaves the
parameter unchanged or quotients by a reflection. In the latter case the
anti-invariant square root is an odd polynomial about the fixed point.
Here we assume the base model and product identity directly. We do not
infer them from an isolated square value or use the Vojta preprint.
We give a four-row cubic below. The analogous five-row existence question
with minimality remains open.

## 1. Rigidity from four full rows

Call rational quantities **small** if their heights (maximum of absolute
reduced numerator and denominator) are $H^{O_d(1)}$. We first show that the
image has a small equation and a small rational polynomial parametrisation.

At most one row loses its degree-$d$ term, since its leading coefficient
is affine with nonzero slope in the label. Choose four full rows. Mark
all their distinct roots over an algebraic closure, recording which of
the four vanish at each and with what multiplicities. At most two labels
can occur at any root since $R_i$ is monic quadratic in $i$. At each
simple root of just one of the four rows, record one outside label
vanishing there if possible. All but at most one such root have a mate,
by the product identity. We only require order at least one of the outside
row. There are at most $4+4d$ labels. The record serves to prove a bound.
The decoder never enumerates records.

For fixed labels and record these constraints are algebraic in the
coefficients and marked roots. Use the open conditions of distinct marks,
full leading terms and birationality. For the last condition require no
relation of total degree below $d$ among $x,U$, tested by full column rank
of the coefficient matrix of the corresponding monomials. Indeed a generic
line pulls back to $d$ points, counted with multiplicity, so the image
degree times the generic mapping degree is $d$. There is no base point at
infinity after homogenising, since $\deg x=d$.

Work at the generic point of any irreducible component over
$\overline{\mathbb Q}$ and let $\delta$ be any derivation of its function
field over the constants, with $\delta t=0$. Consider
$$
W=x'\delta U-U'\delta x,\qquad \deg W\le 2d-1 .
$$
At a moving mark $a$ use $D=\delta+(\delta a)\partial_t$.
This leaves the determinant unchanged and preserves divisibility by each
power of $t-a$. A row of order $r$ forces order at least $r-1$ in $W$,
by writing it as $x'DR_i-R_i'Dx$. Two distinct rows of orders at least
$r,h$ force order at least $r+h-1$ by taking their determinant, a nonzero
constant multiple of $W$. Every mark therefore contributes at least half
its selected multiplicity, except for a possible loss of $1/2$ at one
unmatched simple root. Total order is at least
$\lceil(4d-1)/2\rceil=2d$. Thus $W=0$.

Let $F$ be the implicit irreducible equation, normalised by setting one
nonzero coefficient to one. The vector $(\delta x,\delta U)$ is a rational
multiple of $(x',U')$ since $x'\ne0$. Differentiate $F(x,U)=0$ both ways.
Then $(\delta F)(x,U)=0$, so $F$ divides $\delta F$ and normalisation
forces $\delta F=0$. Characteristic zero and the arbitrariness of $\delta$
make every coefficient constant on the component. This reasoning allows
singular images, even if $x'$ and $U'$ vanish together at some marks.

### Fixing the parameter over the rationals

Two birational polynomial parametrisations of the same image differ by an
affine change of parameter. The change is an automorphism of the rational
function field and preserves the unique pole of $x$. Translate to kill the
$t^{d-1}$ coefficient of $x$. The positive exponents $j$ still occurring
in either coordinate have gcd one, since otherwise both are polynomials
in a proper power. Choose one nonzero coefficient $a_j$ for each such
exponent and bounded integers $b_j$ with $\sum j b_j=1$. Impose
$\prod a_j^{b_j}=1$. Under $t\mapsto wt$ this product scales by $w$, so
the change exists over $\mathbb Q$ for a rational model. There are only
boundedly many choices for fixed $d$ if we fix one Bézout vector per set
of exponents.

Each normalised system now has finitely many solutions. The image is
constant on each component, the affine freedom has been removed and the
marks are roots of nonzero polynomials. Split open conditions into finitely
many charts and impose nonvanishing by adjoining reciprocals. All systems
have bounded numbers of variables and equations and bounded degrees in
terms of $d$ alone. The integer coefficients have size $H^{O_d(1)}$.
Consequently the number of solutions per record is $O_d(1)$ and rational
coordinates are small. Taking the unique relation of degree at most $d$
by linear algebra also gives a small primitive implicit equation.

Here and below the fixed-size elimination step can be justified directly.
Use a degree-compatible Gröbner basis algorithm over the rationals. A
nonzero remainder strictly enlarges the leading monomial ideal. Degrees
at most double per addition, so the tree of possible sequences of new
leading monomials is finitely branching and has no infinite branch by
the ascending chain condition. Thus for fixed initial sizes even the
number of additions is bounded independently of coefficients. Process
each pair once. Graded division in bounded degree uses boundedly many
arithmetic operations. For a finite solution set the standard monomials
are bounded in number, since the leading ideal contains a pure power of
each variable. Characteristic polynomials of coordinate multiplication
on the quotient vanish on the corresponding coordinates. This proves
the height bound by the rational root theorem and gives a polynomial bit
algorithm by factoring over $\mathbb Q$ and testing tuples of rational
roots. An inconsistent system is discarded immediately upon obtaining 1.

## 2. Discovering the model

Build the exact integer relation lattice on all monomials of total degree
at most $d$ evaluated at $(x_0,U_0)$. For the list $(1,v_1,\ldots,v_n)$
use basis $e_j-v_j e_0$, $1\le j\le n$. Its rank
$n=\binom{d+2}{2}-1$ is fixed. The first vector from
[LLL](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf)
has length within a fixed factor of the shortest, so is small.
An independent relation would restrict to a nonzero polynomial of degree
at most $d^2$ with small coefficients in the normalised parameter. Its
rational root $t_0$ would be small, forcing $N$ small. Increase $C_d$ to
exclude this. Therefore LLL recovers $F$ up to scale.

Solve $F(x(t),U(t))=0$ by coefficient comparison with the normalisations
above. Every nonconstant candidate of the indicated degrees is birational
because the image has degree $d$. This is again a finite system. For each
rational solution try all rational common roots of $x(t)-x_0,U(t)-U_0$.
On arbitrary inputs check the degree and absolute image conditions by
testing for a parametrisation with the rank condition above, discarding
spurious candidates. In particular any degree-$d$ equation returned by
LLL that admits such a model is a scalar multiple of its implicit equation.

For each candidate rescale the parameter to be integral at the input.
If $a$ is the leading coefficient of $x$ after clearing denominators,
the rational root theorem gives $a t_0\in\mathbb Z$. Use this new
parameter and rename the resulting small polynomials $x,U$. The promised
$s$, if present, is still small as a rational root of some $R_i$.
No height bound on $Q$ or $c$ is needed.

This also gives a coverage bound. There are $O_d(H^{4+4d})$ records up
to the bounded choices of incidence types. For a fixed small normalised
model, the integral parameter satisfies
$|t_0|\le H^{O_d(1)} X^{1/(2d)}$ for $N\in[X,2X)$ by the leading term of
$x$. Thus the number of distinct inputs for $H=X^{o(1)}$ is at most
$X^{1/(2d)+o(1)}$, regardless of the support size.

## 3. When a hidden root is needed

Test by gcd the common coefficient denominator of $x,U$ and the numerator
of the leading coefficient of $M$. They are small, so a nonunit already
splits $N$. If $M$ is reducible take a primitive integral irreducible
factor $J$ of degree $1\le j\le d$. It has small coefficients by clearing
denominators and bounding the leading coefficient and roots. For large
enough $C_d$, leading terms dominate and
$$
|t_0|=N^{1/(2d)}H^{O_d(1)},\qquad
|J(t_0)|=N^{j/(2d)}H^{O_d(1)}
$$
with two-sided multiplicative bounds. Since $J(t_0)$ divides a small
denominator multiple of $N$, its gcd with $N$ exceeds one and is below $N$.

If $M$ is irreducible and the product is $cQ^2$, its nonzero square
specialisation makes $c$ a rational square. Modulo $M$ one of the two
polynomial signs $\prod(x+i)\pm\sqrt c Q$ vanishes. At every prime of
$N$ surviving the coefficient checks, the square root polynomial is
integral locally by Gauss's lemma, and the leading coefficient of $M$
is a unit. Division by $M$ preserves local integrality, so the same sign
vanishes modulo the entire integer $N$. This contradicts the useful
unit split. See also the [parabola argument](discover-parabola.md#3-first-try-rational-polynomial-factors).

It remains to find $s$ when $M$ is irreducible and the product is
$c(t-s)Q^2$. We treat this as a list recovery problem.

## 4. A square-root bound on the residue lists

Take an odd prime $p>d$ preserving coefficient denominators as units,
the degree of $x$ and squarefreeness of $M$. Work over $\mathbb F_p$.
For each $i\in\mathbb F_p$ factor $R_i$ and form its vector of irreducible
factor multiplicities modulo two, dropping constants. No row is identically
zero because $M$ is squarefree of degree $2d$.
Compute
$$
S_p=\{b\in\mathbb F_p:\ [t-b]\text{ belongs to the binary span of the row vectors}\}.
$$
Here $[t-b]$ denotes the single coordinate vector. Gaussian elimination
suffices. Even trial division by all monic polynomials through degree $d$
costs polynomial time in $p$ for fixed $d$.

For every such $p$ not dividing the denominator of $s$, the residue of $s$
lies in $S_p$. The product has nonzero reduction. Normalise $Q$ to have
minimum coefficient valuation zero at $p$ and absorb the scaling into $c$.
Gauss's lemma makes the adjusted $c$ a unit. Reducing the identity then
cancels every even repetition of an offset residue. This works even for
collisions and drops of row degree.

**Lemma.** $|S_p|=O_d(\sqrt p)$ uniformly over all these reductions.

For each $b$ choose one witnessing subset $J_b\subseteq\mathbb F_p$, so
$\prod_{i\in J_b}R_i=c_b(t-b)Q_b^2$. On the smooth curve $z^2=M(t)$ use
the involution $\bar z=-z$ and the function
$$
L_b=\frac{\prod_{i\in J_b}(x+i+z)}{Q_b},\qquad
L_b\bar L_b=c_b(t-b).
$$
All point orders may be taken over the algebraic closure. At infinity
there are two points $P_+,P_-$ exchanged by the involution since the
leading coefficient of $M$ is a nonzero square. At both, $t$ has pole
order one and $z$ has pole order $d$. Thus the orders of $L_b$ there
sum to $-1$ and are $O_d(p)$ in absolute value. Indeed the numerator has
at most $p$ factors with pole orders at most $d$ and the denominator is a
polynomial. This gives lower bounds on both orders and the sum gives
upper bounds.

Exclude a fixed exceptional set of finite base values consisting of roots
of $M$ and all roots of rows having a repeated root. This costs $O_d(1)$.
Indeed $R_i$ is irreducible as a polynomial in the indeterminate $i$ over
$\overline{\mathbb F}_p(t)$ because its discriminant is $4M$. It is monic
in $i$, hence also irreducible in the two-variable ring and, by Gauss,
over $\overline{\mathbb F}_p(i)$ as a polynomial in $t$. Its generic
$t$-degree is $d<p$, so it is separable. The resultant with its $t$
derivative is therefore a nonzero polynomial in $i$ of bounded degree.

Away from this exceptional set and $b$, a vanishing row must be paired
with exactly one other row. Both roots are simple. For labels $i,j$,
$x+i=-(x+j)\ne0$ there. Consequently exactly one numerator factor vanishes
simply on each sheet and $Q_b$ cancels it. All finite orders there are
zero. At a nonexceptional $b$ itself there is one simple zero on one sheet
and order zero on the other. At exceptional values the orders are bounded
in terms of $d$ because at most two labels can vanish and their degrees
are bounded. At a branch point the ramification index is two, which
changes this bound by at most a constant factor.

Discard the $O_d(1)$ exceptional candidates $b$. Group the others by their
vector of orders at all points above the exceptional set. There are only
$O_d(1)$ groups. Within a group let $k_b=\operatorname{ord}_{P_+}L_b$.
For two unordered pairs of distinct elements with
$k_a+k_b=k_e+k_f$, consider
$$
D=L_a L_b\bar L_e\bar L_f .
$$
At every exceptional point the orders cancel because the norm has order
zero there and the four vectors agree. Elsewhere finite orders are
nonnegative. At each infinity the order is $-2$.

Since the affine curve is smooth, a function regular at every finite
point is $A(t)+zB(t)$ with polynomial $A,B$. Equivalently take its even
and odd parts, noting that the odd part vanishes at every branch point
and division by $z$ is regular there. Both parts have pole order at most
two at both infinities. For $d\ge3$ this forces $B=0$. Hence
$$
D^2=D\bar D=\text{constant}\cdot(t-a)(t-b)(t-e)(t-f).
$$
The two unordered pairs coincide. Thus within each group the sums from
distinct pairs are distinct integers in an interval of length $O_d(p)$.
This proves the lemma. The degree threshold is visible here. For $d=2$
the term $z$ itself has allowed pole orders.

## 5. From lists to a rational root

Use the lattice interpolation principle from
[Guruswami, Sahai and Sudan on Chinese remainder codes](https://people.csail.mit.edu/madhu/papers/2000/gss-conf.pdf).
Here the unknown is rational and the residue lists come from section 4.
The following elementary parameters suffice.

Let $B$ be the bit length of $N$, $P=B^4$, and use all primes in
$[P,2P]$ passing the explicit good reduction checks. Put $W=\sum_p\log p$
over retained primes. Since the excluded coefficient and discriminant
integers have $O_d(B)$ bits, the prime number theorem gives $W=\Theta(P)$.
The additionally unknown primes dividing the denominator of $s$ cost
$O_d(B)$ in this sum. We have increased $C_d$ so the height of $s$ is at
most $N$.

Choose $D=1+4\max_p |S_p|=O_d(\sqrt P+1)$. Form the lattice of integral
coefficient vectors of polynomials $f$ of degree at most $D$ satisfying
$f(b)=0\bmod p$ for every $b\in S_p$. The lattice has full rank and log
determinant at most $\sum_p |S_p|\log p\le DW/4$. Each condition multiplies
the index by at most $p$. To implement one step, evaluate the current
basis modulo $p$, use one nonzero entry to clear the others by integer
row operations, then multiply its row by $p$. Skip a zero column.
The polynomial number of updates each adds $O(\log p)$ bits to the
maximum entry length. On an empty collection of primes return failure.

LLL gives a nonzero $f$ with $\log\|f\|_2\le W/4+O(D)$. Write $s=u/v$
in lowest terms. Then
$$
|v^D f(u/v)|\le \sqrt{D+1}\|f\|_2 N^D
\le \exp(W/4+o(W))
$$
since $D\log N=O_d(B^3)$. Yet this integer is divisible by a product
of distinct primes of logarithm at least $W-O_d(B)$. It must vanish.
Factor $f$ over $\mathbb Q$ and try every rational root. All dimensions,
degrees and coefficient bit lengths are polynomial in $B$ at fixed $d$.
No choice of a residue from each list is needed.

## 6. Extracting a factor without the twist or support

For the true $s$, let $\tau$ be a root of irreducible $M$, whose leading
coefficient is $\alpha^2$, $\alpha=\operatorname{lc}(x)$. At $\tau$
every row is $(x(\tau)+i)^2\ne0$ by degree. Thus
$\xi^2=c(\tau-s)$ for $\xi=\prod(x(\tau)+i)/Q(\tau)$ in $\mathbb Q(\tau)$.
Since $\tau=s+\xi^2/c$, its monic minimal polynomial $h$ has degree $2d$.
The conjugates of $\xi$ have distinct nonzero squares, so
$$
h(Z)h(-Z)=\frac{c^{2d}}{\alpha^2} M(s+Z^2/c).
$$
The polynomial $\alpha c^{-d} h(\sqrt c Z)$ is of the form
$g(Z^2)+Z j(Z^2)$ with $g\in\mathbb Q[L]$, $j\in\sqrt c\,\mathbb Q[L]$,
of degrees $d$ and at most $d-1$. Consequently
$$
M(s+L)=g(L)^2-L j(L)^2,\qquad \operatorname{lc}(g)=\alpha .
$$

Find the rational possibilities for $g$ **without knowing $c$**.
Use coefficient comparison over the algebraic closure. Each solution
corresponds to choosing one root from each opposite pair of roots of
$M(s+Z^2)$, with leading coefficient fixed. This polynomial is squarefree
since $M$ is separable and $M(s)\ne0$. Thus the system is finite. Use
the coordinate polynomials from section 1 for the coefficients of $g$
only, allowing nonrational $j$. Trying all tuples of rational coordinate
roots is harmless. For the true $s$, this proves smallness of $g$ even
when the original twist has large height.

Set $G=g(t_0-s)$. For the right choice, $G^2-N$ is a rational square
because $c(t_0-s)$ is one. Test this exactly and write $R$ for its
nonnegative rational square root. The denominator of $G$ is small and
$|G|\le N^{1/2} H^{O_d(1)}$. If $G=a/b$ is reduced, then $bR$ is an
integer and $(a+bR)(a-bR)=b^2N$. Both integer factors are nonzero and
of magnitude below $N$ for large $C_d$. Their gcds with $N$ are proper
since neither factor can carry all of $N$. This completes the proof.

## 7. A four-row cubic attaining the coverage exponent

Let $n\equiv1\bmod6$ with $n\ge7$. Put
$$
C=n(n^2+3)/2,\qquad
N=C^2-3n^2=n^2 J,\qquad J=(n^4+6n^2-3)/4 .
$$
Here $0<3n^2<2C-1$, so $x_0=C-1$ and $U_0=3n^2-2C+1$.
This is birational since $n^2$ and hence $n=2C/(n^2+3)$ are
recoverable. All four offsets $-2,0,2,4$ are full. In order the rows are
$$
-3(n-1)(n^2+3),\quad -(n-1)^3,\quad
(n+1)^3,\quad 3(n+1)(n^2+3).
$$
Their product is $Y^2$ with $Y=3(n^2-1)^2(n^2+3)$.
A positive single row fails to be square by reduction modulo 3 or
odd 3-adic valuation. Both same-sign pairs have odd 3-adic valuation.
Mixed pairs and negative singles have the wrong sign. Taking complements
handles triples, proving minimality. The extra offset 1 gives $3n^2$,
explaining the nonsquare constant in the five-row control.

Both $n$ and $J$ are coprime to 6, and $\gcd(n,J)=1$ by reduction
modulo primes of $n$. With $A=(C^2-1)(C^2-9)$ a prime dividing both
$A$ and $N$ would force $3n^2=1$ or $9$ modulo that prime. It cannot
divide $n$. Substituting $n^2=1/3$ or $3$ in $4J$ gives $-8/9$ or
$24$, impossible away from 2 and 3. Direct polynomial division gives
$n^2\mid A-Y$ and $J\mid A+Y$ over $\mathbb Z[1/2]$. Thus the two
integer gcds are exactly $n^2,J$, both proper.

The input increases with $n$ and has degree six, giving
$\Theta(X^{1/6})$ distinct inputs in $[X,2X)$. This matches section 2
for fixed offsets at degree three. The family has a built-in shortcut.
$\gcd(x_0+1,N)=\gcd(C,3n^2)=n$ since $n$ is coprime to 6 and
$C/n=(n^2+3)/2$ is coprime to $3n$. These inputs have a repeated factor.
They provide no evidence for a high success rate on independent semiprimes.

## What was checked

Run **python3 check_rigidity.py**. The [script](check_rigidity.py) tests
parts of the argument with small parameters. It is not a general
implementation of the asymptotic algorithm. [Recorded output](rigidity-checks.txt)
covers the following cases.

* On the [hidden parabola](hidden-square.md), three internal marks leave
  one deformation after fixing the leading two coefficients of $x$.
  The external mate raises the rank from three to four.
* For $x=-t(t^2+3)/2,\ U=3t^2$ the offsets $-3,-1,1,3$ give a full-rank
  incidence Jacobian including triple roots and a conjugate pair. Adding
  offset zero yields three times a square. This checks geometry only.
  It cannot supply a nonzero rational square product on all five rows.
* The four-row family is checked on 101 successive parameters, including
  every proper nonempty subset, both signs and the shortcut.
* For $R_1=v(v-7)$, $R_2=v(v-2)^2$, take $x=(R_2-R_1-3)/2$,
  $N=(x+1)^2-R_1$, $v=7+w^2$, $w=10^{18}$. The curve has small coefficients
  by construction. The script starts the cubic recovery with $N$ alone.
  After the rank-nine LLL step it removes the leading slope and completes
  the square in the resulting quadratic equation in $x$. Dividing out the
  double root gives a rational parameter $t=v-7/2$. Modular elimination
  at 21 good primes and interpolation return both $-7/2$ and $7/2$.
  Only $7/2$ passes the implemented split test. The lists at the three
  smallest retained primes are independently checked by enumerating
  the subset span. The test uses degree 11 and verifies the integer
  size inequality directly for height seven.
  Here the twist is a square, so rational factorisation of $M(s+Z^2)$
  suffices. The resulting two gcds match direct evaluation of both signs.

The last control has only **two** rows. The [degree hierarchy](degree-hierarchy.md)
also gives two-row families. The next existence test is a birational
cubic with at least five participating rows, a nonzero square at rational
parameters and a useful minimal unit split. Uniformity as $d$ grows,
two-place curves and accidental squares remain outside the proof.
