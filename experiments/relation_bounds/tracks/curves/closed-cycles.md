# Fixed centred parabolas have a sharp eighth-power bound

Fix rational $K\ne0,D$ and at least five distinct fixed rational offsets. Set
$$
x=(t^2-D)/(2K),\quad N=x^2-t,\quad R_v=t+2vx+v^2.
$$
For integral $x,N$ with $X\le N<2X$, at most $O_{K,D,\text{offsets}}(X^{1/8})$ distinct inputs give a minimal square dependency of these nonzero signed rows. The [five-row family](README.md) attains this exponent even with proper unit gcds. This is unconditional and nonuniform in the fixed data. The proof uses rational torsion and integral points, independently of Vojta.

## Which rows could pair all their roots?

If the product is a constant times a polynomial square, offset zero is absent by degree parity. Each remaining quadratic with distinct roots must share each root with another row. At a fixed root there are at most two offsets by the monic quadratic in $v$. Distinct rows can only meet at $t=vw$ by subtraction, giving
$$
v^2w^2+K(v+w)-D=0.
$$
A repeated-root row already contributes even multiplicity and cannot repair a simple root. Two distinct offsets cannot share both roots since the only common value is $vw$. Thus the simple-root rows form disjoint simple cycles. Repeated-root rows are isolated and their discriminant $1+4v^2(D-Kv)/K^2$ vanishes, allowing at most three such offsets.

For a directed edge $(u,v)$ put
$$
P=(u,1+2u^2v/K),\quad T=(0,1),\qquad E:\ y^2=1+4u^2(D-Ku)/K^2.
$$
The line through $T,P$ has slope $2uv/K$ and third intersection at abscissa $v$. Reflection gives $(v,-1-2uv^2/K)$, exactly the point encoding $(v,w)$ since $w=-K/v^2-u$ by Viète. On a smooth cubic the edge step therefore adds $T$ with identity at infinity. A cycle of length $m$ forces **exact** order $m$ because the first $m$ abscissae are distinct.

If $D=0$, the horizontal line at $T$ has triple contact, so only triangles occur. In a triangle $u,v,w$, subtracting $u^2(v+w)=v^2(u+w)=-K$ gives $uv+uw+vw=0$, hence $uvw=K$. Its leading product is $1/K^2$, making the triangle itself a square dependency. This contradicts minimality for five or more rows.

## No cycles when D is nonzero

Divide offsets by $D/K$ to normalise $K=D=k=K_{\rm old}^4/D_{\rm old}^3$. The only singular case is $k=-16/27$. Here
$$
y^2=(27/4)(u-2/3)^2(u+1/3).
$$
The node corresponds to a repeated-root offset, excluded from cycles. Write $z=y/(u-2/3)$ and $a=3\sqrt3/2$. For the three intersections of a nonvertical line with the cubic the product of $(z-a)/(z+a)$ equals one when the line avoids the node. Indeed substituting $u=4z^2/27-1/3$ gives a cubic taking equal values at $\pm a$. Our lines have three distinct smooth intersections by their abscissae $0,u,v$. Reflection reciprocates this ratio, so each step multiplies it by the ratio at $T$, where $z=-3/2$. Its absolute value exceeds one, ruling out cycles.

In the smooth case let $x_j$ denote the abscissa of $jT$. The tangent and chord rules give
$$
x_1=0,\qquad x_2=1,\qquad x_{j+1}=-k/x_j^2-x_{j-1}.
$$
Indeed the two other abscissae on a line through $T$ sum to minus $k/4$ times its squared slope plus one, and their product is $k/2$ times the slope. The lines for addition and subtraction at $jT$ have slopes $(\pm y_j-1)/x_j$. Up to $j=m-2$ the recurrence from $j=2$ never divides by zero since only $\pm T$ have abscissa zero. Orders three and four are excluded by $x_2=1,x_3=-k$ respectively.

By [Mazur's theorem](https://math.mit.edu/classes/18.782/2023sp/LectureNotes24.pdf) the remaining possibilities are below. For $i=\lfloor(m-1)/2\rfloor$, the numerator of $x_i-x_{m-i}$ must vanish. Dropping nonzero constants and powers of $k$ gives

| $m$ | Necessary polynomial |
|---|---|
| 5 | $k+1$ |
| 6 | $2k+1$ |
| 7 | $k^2-k-1$ |
| 8 | $k^2+4k+2$ |
| 9 | $3k^3+4k^2+3k+1$ |
| 10 | $(k+1)(k^3-5k^2-5k-1)$ |
| 12 | $(2k+1)(2k^4+4k^3+10k^2+10k+3)$ |

The rational root test leaves just two curves. Both have rank zero and too few rational points even counting both signs. The linked records give the arithmetic data. To reproduce the upper bounds with a proof-enabled Sage installation, use `E.rank(proof=True)` and `E.torsion_order()` for `EllipticCurve([0,-1,1,0,0])` and `EllipticCurve([0,1,0,-1,0])` respectively.

* $k=-1$ gives $Y^2+Y=u^3-u^2$ with $Y=(y-1)/2$, [11.a3](https://www.lmfdb.org/EllipticCurve/Q/11/a/3), order five.
* $k=-1/2$ gives $y^2=Z^3+Z^2-Z$ with $Z=2u-1$, [20.a3](https://www.lmfdb.org/EllipticCurve/Q/20/a/3), order six.

In each case infinity and $\pm T$ are unavailable, leaving at most three points for a cycle of length at least five. Run `python3 check_cycles.py` for the [exact checks](cycle-checks.txt) of the recurrence table and a separate division-polynomial calculation. These checks do not certify the database ranks.

## Counting the remaining specialisations

The preceding argument excludes constant times square products for minimal witnesses. Clear fixed denominators and strip square factors, obtaining $\prod R_v=H(t)Q(t)^2$ with $H$ a nonconstant squarefree polynomial in $\mathbb Z[t]$ and $Q\in\mathbb Q[t]$. A nonzero square product requires $H(t)$ to be an integer square since $t=x^2-N$ is integral. Write $|t|\le L=O(X^{1/4})$ by quartic growth.

* Linear $H$ gives $O(\sqrt L)$ choices by counting squares.
* Quadratic $H=at^2+bt+c$ gives $(2at+b)^2-4aY^2=b^2-4ac\ne0$. For positive nonsquare $a$ this gives $O(\log(2L))$ by the [fixed-norm argument](README.md). Otherwise factorisation or definiteness gives finitely many.
* Higher degree gives finitely many by [Siegel's integral point theorem](../../relation-bounds.tex) since $Y^2=H(t)$ is smooth of positive genus after smooth completion.

Thus the proposed cycle cannot raise the exponent. The linear case forces a quadratic substitution and the [polynomial sign test](polynomial-splits.md) remains relevant for proper gcds. This count bounds coverage of independent inputs, without claiming that every isolated witness presupposes a factor. A next test is to allow a nonzero shift $x=((t-h)^2-D)/(2K)$, where the edge equation instead contains $(uv-h)^2$ and the marked cubic point need no longer have horizontal tangent.
