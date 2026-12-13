# Recovering the parameter with at most one square root

**12 December 2026. Proposed results in the fixed-curve model.** There are two different questions. [Polynomial degree](degree-hierarchy.md) measures the input to a gcd. Here we ask which operations recover a parameter that already encodes the factors.

Use the [finite-test hypotheses](finite-tests.md#model-and-bounds) with at least five fixed offsets, minimal square products and useful unit splits on a fixed finite union of algebraic curves. Write $U=x^2-N$ as before. All menus are finite and fixed before seeing $N$. The powers below count pairs in $[X,2X)$ missed by the entire menu.

| Allowed tests | Upper bound on misses |
|---|---|
| Polynomial gcds in $x$ of degree at most three | $O(X^{1/8})$ |
| Arbitrary fixed rational functions of $x,U$, with gcds on the reduced numerator and denominator | $O(X^{1/8})$, sharp |
| Polynomial gcds in $x$ of degree at most four, plus polynomial evaluation after one square root of a rational affine expression in $x,U$ | $O(X^{1/10})$ |
| Rational arithmetic, plus one square root of a rational affine expression in $x,U$ | $O(X^{1/12})$, [sharp](nodal-cubic.md) |
| Rational arithmetic, plus one square root of a rational function in $x,U$ | $O(\log X)$ via parameter recovery |

Sharpness of the third and fifth bounds remains open. Each test can try both signs of one exact rational square root. A failed divisibility check, pole or nonsquare rejects the candidate. The free inputs include the original bucket $x$ and $N$, with $x$ available by testing a bounded neighbourhood of $\lfloor\sqrt N\rfloor$. Integer rounding of new expressions, variable loops and growing menus are outside the rational lower bound.

There is a trivial one-root solution for a **specified** successful row list, namely computing $Y=\sqrt{\prod R_i}$ itself. The content of the last row is that the same budget recovers the *normalisation parameter* and hence the precomputed polynomial factors even without using $Y$ as an input. In the middle rows the radicand is restricted to be affine. All the upper bounds are unconditional on fixed curves. Global confinement for one fixed pattern remains conditional on the [page 4 hypothesis](../../relation-bounds.tex). There is no estimate on the cost of discovering the curves.

## 1. The ambiguity has order at most two

By the [lifted-curve reduction](finite-tests.md#1-lift-before-parametrising), outside $O(\log X)$ pairs we have finitely many polynomial triples $x(t),U(t),Y(t)$ at integral $t$, from normalising $Y^2=\prod R_i$ over a base curve with one place at infinity on the lift. The normalisation is birational, so
$$
\mathbb Q(t)=\mathbb Q(x(t),U(t),Y(t)).
$$
The fixed rescaling used to clear parameter denominators preserves this equality. Using an arbitrary non-birational reparametrisation would invalidate the argument.

Put $K=\mathbb Q(x(t),U(t))$. Since $Y^2\in K$, the extension $\mathbb Q(t)/K$ has degree one or two. In degree one the parameter itself is a rational function of the two known coordinates. In degree two its nontrivial automorphism fixes $x(t)$, hence preserves its only pole, infinity. It must send $t$ to a linear polynomial (a single simple pole at infinity), and involutivity gives $t\mapsto 2c-t$ with $c\in\mathbb Q$. Therefore
$$
K=\mathbb Q(s),\qquad s=(t-c)^2 .
$$
Indeed $s$ is invariant and $[\mathbb Q(t):\mathbb Q(s)]=2$. Both $x,U$ are polynomials in $s$, and $s$ is rational in $x,U$. The two parameters give the same base point and opposite $Y$. This proves the one-root recovery assertion. Once $t$ is known use the fixed [polynomial factors or constant test](finite-tests.md#2-degree-and-the-two-signs). Poles of fixed nonzero denominators cost only finitely many parameters.

**Constructing the inverse on a given parametrisation.** For the supplied coordinates $a,b$ compute over the function field the monic gcd
$$
\gcd_T\big(x(T)-a,\ U(T)-b\big).
$$
At the generic point its roots are exactly the images of $t$ under embeddings fixing $K$. Indeed each common root is transcendental over $\mathbb Q$ since $x(T)=a$ is nonconstant at the generic point. Substitution thus defines such an embedding. The roots are simple in characteristic zero. The gcd is $T-t$ or $(T-c)^2-s$ respectively. Euclidean division uses rational functions of $a,b$ and only boundedly many steps for this fixed family. Its generic steps specialise correctly except where a leading coefficient or denominator degenerates. Check returned parameters against both coordinates. This is a practical inverse procedure when the polynomials have already been supplied.

## 2. Why exact division alone can fail

On the [eleven-offset family](hidden-square.md), $x,U$ are polynomials in $s=w^2$ and $N=P(s)$ with $P$ primitive irreducible. Any fixed rational function restricts to $a(s)/b(s)$ with coprime polynomials over $\mathbb Q$, scaled to integer coefficients. Identically undefined tests can be discarded. For each of $a,b$ coprime to $P$, the gcd with $N$ divides a fixed nonzero resultant. If $P$ divides one, Gauss's lemma gives divisibility by the whole input, and the other is coprime to $P$. The identically zero function is harmless.

Take $w$ odd and divisible by all odd primes in these resultants and the eleven unit checks. As in the original construction $P(0)=4$ and $P(w^2)$ is odd. Reduction of the evaluated fraction cannot change the whole-input gcd to a proper one because the opposite entry is coprime to $N$. Thus even testing both reduced entries fails simultaneously on $\Theta(X^{1/8})$ useful inputs after removing the minimality exceptions. Finite branching between fixed rational expressions can only select from this same finite menu.

One affine square root suffices on the entire example:
$$
w=\sqrt{(U+2x-59)/400}.
$$
The sign exchanges the two factors. This proves an operation separation with five participating rows and a full window of units.

## 3. Lowering the residual exponent with affine radicands

Write $d=\deg x(t)$. As in the [earlier degree argument](finite-tests.md#2-degree-and-the-two-signs), choose $V=U-\lambda x$ of degree $1\le r<d$. The cases $d=2,3$ already have polynomial tests in $x$ of degree at most three. For $d=4$ we prove that either a polynomial test in $x$ of degree at most four works or one affine square root recovers $t$.

Suppose $N(t)$ is reducible, since an irreducible input polynomial on a useful family permits a fixed constant test. Let $F$ be an irreducible factor of degree at most four. The residue of $x$ modulo $F$ has a minimal polynomial $p$ of degree at most four. If $N\nmid p(x)$ we have a polynomial split by the [degree criterion](degree-hierarchy.md#the-exact-algebraic-test-on-a-supplied-family). Otherwise the subalgebra generated by $x$ in $\mathbb Q[t]/(N)$ has dimension at most four. This subalgebra also contains $V$ because $U\equiv x^2\bmod N$.

* For $r=1$, the powers $1,V,\ldots,V^4$ have distinct degrees below eight and are linearly independent modulo $N$.
* For $r=3$ use $1,V,x,V^2,xV$, of degrees $0,3,4,6,7$.
* For $r=2$, write $V=a(t-c)^2+b$ and put $s=(V-b)/a$. Then $1,s,s^2,s^3$ have degrees $0,2,4,6$. Subtracting the even part of $x$ in $t-c$ leaves a polynomial of degree one or three if it is nonzero, again giving five independent elements. The only remaining case is $x\in\mathbb Q[s]$, where the affine radicand $s$ recovers $t=c\pm\sqrt s$ directly.

This reasoning also handles repeated factors of $N$. In particular no smoothness assumption on the plane model is needed. The remaining $d\ge5$ cost $O(X^{1/10})$ by parameter counting.

With rational operations the degree-five case also falls to the inverse in section 1. A nontrivial involution forces $x$ even about $c$ and therefore of even degree. Only $d\ge6$ remain, costing $O(X^{1/12})$. The same observation applies at every odd degree.

## 4. A test at degree six

On a degree-six double cover the base has a cubic $x(s)$ and a remainder $V(s)$ of degree one or two. A linear remainder gives $s$ directly. Otherwise write
$$
x=a(s^3+B s^2+C s)+d_0,\qquad V=e(s^2+A s)+g,\qquad
\Delta=A^2-AB+C,\qquad q=s^2+A s+\Delta.
$$
Here $a,e\ne0$. Let $L$ be the rational linear span of $1,x,V$. Both $q$ and $sq$ belong to $L$, by subtracting $(B-A)q$ and a constant from $x/a$. Hence $L$ consists exactly of the polynomials of degree at most three that are constant modulo $q$. In particular $s=(sq)/q$ is available rationally. A square root of the quadratic expression $(sq)q$, divided by $q$, recovers $\pm\sqrt s$ away from its finitely many zeros.

**A single affine radicand recovers the missing parameter over the function field exactly when $\Delta$ is a rational square.** In fact $\sqrt H$ for $H\in L$ generates $\mathbb Q(s)(\sqrt s)$ precisely when $H/s$ is a nonzero square in $\mathbb Q(s)$, by squaring a linear combination of $1,\sqrt s$. Since $H$ is a polynomial of degree at most three this forces $H=s(us+v)^2$ for rational $u,v$ by unique factorisation. The coefficient of $s$ in the remainder modulo $q$ is
$$
(v-Au)^2-\Delta u^2 .
$$
It vanishes for a nonzero pair exactly as claimed. This criterion concerns recovery of the parameter. Another factorisation method might avoid recovering it.

There is a further restriction from the row identity. In the nontrivial double cover the involution negates $Y$, so $\prod R_i=Y^2=sQ(s)^2$ for a polynomial $Q$. Suppose $\Delta$ is nonsquare. Then $q$ has distinct nonzero roots $s_1,s_2$ with product $\Delta$ (a repeated root would give a square). All rows are constant modulo $q$. If their product has a nonzero common value $b$ at these roots, then
$$
\Delta=\left(\frac{b}{Q(s_1)Q(s_2)}\right)^2
$$
is a rational square by symmetry. Thus at least one row vanishes at both. A single vanishing row would have to vanish to even order at both roots, impossible for a nonzero polynomial of degree at most three. At most two rows can vanish since the equation in the offset is a monic quadratic. Consequently **exactly two** rows must pass through the common point of the two branches. Their offsets $i,j$ force $x=-(i+j)/2$ and $U=ij$ there.

The [nodal cubic families](nodal-cubic.md) realise this configuration with five rows. They defeat fixed finite menus of rational gcd tests even with an affine square root on a positive proportion within each family. A quadratic radicand recovers the missing parameter. The following earlier fixtures test the algebraic criterion separately.

[Exact inverse, quartic and degree-six checks](check_parameter_recovery.py) · [Recorded output](parameter-recovery-checks.txt).
