# Connected five-row patterns when the midpoint row drops degree

**12 December 2026. Proposed finiteness result with an exact elimination
check.** The [nodal cubic families](nodal-cubic.md) have two components.
Here we impose connectedness on the same form of cubic and get just
finitely many normalised candidates. Finiteness is ineffective and
allows the possibility of some useful examples.

## Hypotheses

Use a rational quadratic $q(t)$ with distinct roots and the cubic
$$
X=tq/2,\qquad V=q-1,\qquad R_i=(1+it)q+i^2-1 .
$$
Choose five distinct rational labels $1,-1,k,l,m$, all nonzero.
Assume their product is a nonzero constant times $(t-h)$ times a
polynomial square, with $q(h)\ne0$. At an odd root common to two
rows (both orders odd), connect the corresponding vertices. Require
this graph to be connected. In particular this counts shared square
classes over the algebraic closure, ignoring even multiplicities.

**There are only finitely many such tuples $(k,l,m,q,h)$.** We do
not impose arithmetic usefulness or a nonsquare invariant in this
statement. It applies to the two-branch obstruction from
[parameter recovery](parameter-recovery.md#4-a-test-at-degree-six) when
the offset at which the cubic leading term cancels is the midpoint
of the two labels through the node. Translating and scaling those
labels to $\pm1$ then makes $V$ quadratic. The coordinates $2X,V+1$
both vanish on the two branches. Their quotient is a nonconstant
affine parameter $t$, giving the form above. No selected label can
be zero because then the product would have even degree.

The midpoint condition is substantive. For a general pair through
the node, centring the labels at their midpoint can leave a cubic
term in $V$. The theorem also counts models up to normalisation,
not specialisations or integral rescalings.

## 1. Five incidence types

At the two roots of $q$, the rows $R_1,R_{-1}$ must each be simple.
Indeed if one has a second factor vanishing there the total order
is odd, contrary to $q(h)\ne0$. Remove just those two edges for
bookkeeping. Each of $+1,-1$ has one odd incidence left. Each of
$k,l,m$ has one or three. There is one unmatched incidence at $h$.
At most two labels can vanish at any point. Each other shared root is
$$
t_{ij}=-(i+j)/(1+ij),\qquad q(t_{ij})=1+ij .
$$
Here $1+ij=0$ at a shared root forces the original node pair. In
particular no other edge can repeat. A triple root counts once, and
an odd root meeting an even one counts as unmatched.

The [script](check_connected.py) enumerates all $2^9$ subsets of
remaining edges and all choices of unmatched vertex. It tests
connectivity with the node pair restored and quotients by permutations
of $k,l,m$ and interchange of the node labels. The latter is induced by
negating every label and replacing $t$ by $-t$. Write $+$ and $-$ for
the node labels. The names below identify rows of the computation.

| Case | Edges used to specify $q$ | Further edges | Unmatched | One-incidence rows among $k,l,m$ |
|---|---|---|---|---|
| fork | $+k,kl,km$ | none | $-$ | $l,m$ |
| cross | $+k,kl,km$ | $-l$ | $l$ | $m$ |
| triangle | $+k,kl,km$ | $-l,lm$ | $m$ | none |
| tail | $+k,-k,kl$ | $lm$ | $l$ | $m$ |
| chain | $+k,-m,kl$ | none | $k$ | $l,m$ |

The three indicated marks must be distinct since at most two rows can
vanish together. They fix $q$ by interpolation. Equivalently, if $k$
has three specified neighbors and $f$ is the monic product of the
three corresponding linear factors, then
$$
q=(k^2-1)\frac{f(t)/f(-1/k)-1}{1+kt}.
$$
The denominator $f(-1/k)$ cannot vanish since $R_k(-1/k)=k^2-1$.
For the chain the checker uses direct interpolation.

## 2. Elimination certificate

Every further edge gives the equation $q(t_{ij})-1-ij=0$.
A one-incidence row $i$ with neighbor $j$ must have square quotient
up to a constant after division by $t-t_{ij}$. For
$q=a(t^2+B t+C)$, the discriminant of the monic quotient is
$$
(B-1/i)^2-4C-2(B+1/i)t_{ij}-3t_{ij}^2 .
$$
This remains necessary for a triple root. Each case thus has two
equations in $k,l,m$. All divisions above are by quantities nonzero
for the prescribed edges and full rows.

Take numerators and eliminate $m$ by a resultant over $\mathbb Q$.
In the fork use the first numerator and the difference of the two
symmetrically chosen numerators divided by $l-m$. In the triangle
divide the $lm$ equation by $(k-l)(k-m)$ and in the tail by $k-m$.
These label differences cannot vanish. The checker verifies that
the first equation has positive degree in $m$ with leading coefficient
a product of nonzero constants and factors from
$$
k,l,k-1,k+1,l-1,l+1,k-l .
$$
Consequently each admissible pair $(k,l)$ has only finitely many
extensions. The resultant in each case has just one irreducible
factor over $\mathbb Q$ after removing factors from this same list.
The code constructs these polynomials from the incidence equations.
It also compares the quotient discriminants and resultant values
against independently specialised calculations.

Let $F$ be that irreducible factor and take $y$ as in the table.
The remaining variable is the base coordinate. Compute the discriminant
of $F$ in $y$, counting one geometric place per root of odd order and
one at infinity if the discriminant degree is odd. The
[output](connected-checks.txt) gives the following bounds.

| Case | $y$ | Cover degree $d$ | Odd places $b$ | Genus at least |
|---|---|---:|---:|---:|
| fork | $k$ | 8 | 18 | 2 |
| cross | $l$ | 4 | 18 | 6 |
| tail | $l$ | 12 | 28 | 3 |
| chain | $k$ | 10 | 36 | 9 |

If $F$ is geometrically reducible, rational points lie at intersections
of conjugate components, already a finite set. Otherwise pass to the
smooth projective model. Every odd place ramifies. Indeed at an
unramified place over algebraically closed constants all branches
are Laurent series in the base uniformiser. The discriminant is a
square there by the Vandermonde formula, including the leading
coefficient to the even power $2d-2$. Thus Riemann–Hurwitz gives
$g\ge 1-d+b/2$. In all four cases [Faltings' theorem](https://math.mit.edu/~roed/courses/18.782/LectureNotes33.pdf)
gives finiteness of rational points. Singular points of the original
model contribute only finitely many more. Each tuple fixes $h$ by
its unique odd root.

## 3. The triangle has no admissible rational point

Set $a=1/k$, $b=-1/l$, $S=a+b$, $T=ab$. The reversed resultant
factor gives
$$
(3S^2-6S+4)T=S^4-3S^3+3S^2+2S-4 .
$$
Hence
$$
(a-b)^2=(S-2)^2\frac{5-(S-1)^2}{3(S-1)^2+1}.
$$
If $S=2$ then $a=b=1$, excluded. Otherwise $v=S-1$ gives
a rational point on $Y^2=(5-v^2)(3v^2+1)$.
Putting $X=-3v^2-1$, $Z=3vY$ gives
$$
E:\quad Z^2=X(X+1)(X+16).
$$

For clarity here is a rank check using the standard
[descent via a two-isogeny](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf)
(Silverman, *The Arithmetic of Elliptic Curves*, X.4). The partner
curve is $E':Z^2=X(X-9)(X-25)$. For a curve $Z^2=X^3+AX^2+BX$
the descent map gives the square class of $X$, with classes $1,B$
at infinity and $(0,0)$ respectively. Its kernel is the image of
the dual isogeny. Here the product of the two image sizes is
$4\cdot 2^{\operatorname{rank} E}$, by composing the isogenies to get
doubling and using full rational two-torsion. Representatives are
signed squarefree divisors $b$ of $B$. For a nonzero abscissa put
$X=b u^2/v^2$ in lowest square parameters. Then
$b u^4+A u^2 v^2+(B/b)v^4$ must be a square.

* On $E$, only $\pm1,\pm2$ are candidates. For either sign of 2 the
  quartic forces $5\nmid uv$, since otherwise the remaining coefficient
  is a nonsquare modulo 5. But then $X$ is a nonsquare modulo 5 and
  $X(X+1)^2$ cannot be a square there, since $-1$ is a square.
* On $E'$ the candidates are $1,3,5,15$ by positivity. The point
  $(5,20)$ supplies 5. Class 3 would require
  $3u^4-34u^2v^2+75v^4$ square. For one even parameter this is 3
  modulo 4, and for both odd it is 12 modulo 16. Thus 3 and, by
  multiplication by 5, also 15 are excluded.

The image sizes are at most two each, giving rank zero. Good reduction
at 7 gives eight points including infinity, so rational torsion has
order at most eight by injectivity at this odd good prime. The eight
points are infinity, the three points with $Z=0$, and the pairs at
$X=-4,4$. Back-substitution leaves only $v=\pm1$ (the possibility
$v=0$ would require $Y^2=5$). Thus $S=0$ or $2$, both forcing forbidden
labels $a,b\in\{1,-1\}$. This completes the finiteness argument.

The proof neither enumerates all rational points of the four higher
genus cases nor treats a degree drop away from the node midpoint.
