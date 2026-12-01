# Hensel-row compression of the clipped modular hyperbola

The quotient variable in the ten-coordinate count can be eliminated exactly without enumeration. After fixing one lower base-$N$ digit, every lift and every upper phase digit collapse to a single residue-class count. This gives a polynomial-bit formula per lower row and a public product-tree factor detector. It does not give a polynomial evaluator for the whole isolation window because that window can contain a power-sized number of arithmetically distinct rows.

The result sharpens the location of the blocker. The $q$-range in

$$xv=c_s^2+r+N^2q$$

is a representation cost rather than the essential search. The remaining task is an incomplete sum over the lower digit $a$, and the exceptional rows are exactly those on which a public gcd already exposes a divisor. The repository's earlier input-isolation proof states the image-class property. The calculation below supplies the explicit constant-time row evaluator, implements it, and tests the natural product-tree batching construction. [Input isolation](../polylog_factoring_2026_11_27/square-input-isolation.md) · [Packed comparison](../polylog_factoring_2026_11_27/single-quadratic-count.md)

## Exact compression of one row

Put $M=N^2$, $H=(N-1)/2$, and let $c_s=c_0+sNj$ for $s\in\{0,1\}$. Fix a lower digit $a\bmod N$. The variables $t_0\in[0,N)$ and $z\in[0,H]$ represent the contiguous range

$$t=t_0+Nz,\qquad 0\le t<N(H+1).$$

If $(a,N)>1$, every lift $x=a+Ny$ is a nonunit and cannot satisfy

$$x(t-x)\equiv c_s^2\pmod {N^2}$$

because $c_s$ is a unit. Its row count is zero.

Suppose $(a,N)=1$ and choose $U=a^{-1}\pmod {N^2}$. Nilpotence of $Ny$ modulo $N^2$ gives

$$(a+Ny)^{-1}=U-NyU^2\pmod {N^2}.$$

Write

$$a+c_0^2U\equiv t_0+NE_0\pmod {N^2},qquad 0\le t_0<N,$$

and put

$$D=1-c_0^2U^2\pmod N,qquad S=2c_0jU\pmod N.$$

The unique solution phase is then

$$t_s(y)\equiv t_0+N(E_0+Dy+sS)\pmod {N^2}.$$

Let $g=(D,N)$. As $y$ ranges modulo $N$, the upper digit ranges over the single class $E_0+sS\pmod g$, and every value has exactly $g$ preimages. Therefore

$$C_s(a)=g\#\{0\le z\le H:z\equiv E_0+sS\pmod g\}.$$

The last count is one integer division. This formula removes $y,t_0,z,r,q$ together. The public affine selector used by the reduction depends only on $a$, so the signed row contribution is obtained by multiplying $C_1(a)-C_0(a)$ by that selector.

All operands have $O(\log N)$ bits. One row costs one inverse modulo $N^2$, one gcd and a constant number of arithmetic operations, hence $\operatorname{poly}(\log N)$ bit operations. A literal width-$w$ scan costs

$$O\bigl(w\,M(n)\log n\bigr),\qquad n=\lceil\log_2N\rceil,$$

up to the chosen extended-gcd multiplication model. Initialization and endpoint corrections cost $\operatorname{poly}(n)$. There are no child calls or hidden quotient loops.

## The exceptional slopes already contain a divisor

Since $U$ is a unit,

$$g=\gcd(D,N)=\gcd(a^2-c_0^2,N).$$

Thus every row with $1<g<N$ immediately returns a verifiable proper divisor. Rows with $g=1$ have $C_0(a)=C_1(a)=H+1$ and vanish from the contrast. Rows with $g=N$ are the full square-root blocks. The reduction subtracts the two public blocks, while the mixed blocks carry the target frequency.

This suggests batching an interval $I$ with

$$P_I=\prod_{a\in I}(a^2-c_0^2)\pmod N.$$

A proper value of $\gcd(P_I,N)$ is a divisor. If the gcd is $N$, a binary product tree descends until a proper child is found. This construction is public, exact, and returns a divisor whenever $I$ contains a partial-root row. Building the tree from its leaves costs $\Theta(|I|)$ modular multiplications. The tree changes the number of gcd probes, not the leaf construction cost.

For a uniform all-input control, take both $a=c_0+k$ and $a=c_0-k$ for $1\le k\le\lfloor\sqrt N\rfloor$. If $p$ is the least prime divisor, the two values at $k=p$ cannot both have gcd $N$. Otherwise $N/p$ would divide both $2c_0+p$ and $p-2c_0$, hence their difference $4c_0$. Since $N$ is odd and $(c_0,N)=1$, this would force $N/p=1$, contradicting compositeness. At least one leaf returns a proper divisor. The complete construction therefore factors every odd composite input using $2\lfloor\sqrt N\rfloor$ leaves and $O(\sqrt N)$ modular work. This is a correctness control with exponential cost in $n$, and it is asymptotically weaker than the established $N^{1/5+o(1)}$ deterministic record.

## Counterexample to run compression across lower rows

For $N=pq$ squarefree and $c_0$ a unit, the unit rows with noninvertible slope are

$$a\equiv\pm c_0\pmod p\quad\text{or}\quad a\equiv\pm c_0\pmod q.$$

There are exactly $2p+2q-8$ such rows in a complete period. Four have $g=N$, while

$$2p+2q-12$$

have a proper gcd. This is $\Theta(\sqrt N)$ on balanced semiprimes. It does not prove a lower bound for a global arithmetic transform, but it rules out the proposed strategy of representing the contrast by a polylogarithmic list of exceptional rows or constant runs.

The checker chose $j=\lfloor N/3\rfloor$ and obtained the following full-period controls. The transition count is measured after ordinary zero rows are restored.

| $N$ | exceptional rows | proper-gcd rows | nonzero contrast rows | contrast transitions | product leaves |
|---:|---:|---:|---:|---:|---:|
| 10,403 | 400 | 396 | 278 | 552 | 202 |
| 47,053 | 860 | 856 | 574 | 1,148 | 432 |
| 256,027 | 2,016 | 2,012 | 1,340 | 2,676 | 1,010 |
| 1,022,117 | 4,036 | 4,032 | 2,740 | 5,478 | 2,020 |

The nonzero and transition columns are empirical. The exceptional and proper-gcd formulas are exact. On these balanced controls the literal row description grows like $\sqrt N$.

## Verification and decision

The implementation checked 3,632 row counts against independent enumeration over every lift $y$. It checked 56 signed multirow contrasts on $N=9,15,21,25,35,45,77$, including prime powers and repeated factors. The symmetric product tree returned a verified divisor on 145 public $(N,c_0)$ controls, including prime powers and inputs with three distinct primes. It returned the smaller prime on all four scaling fixtures while charging every leaf, multiplication and gcd node.

```sh
python experiments/polylog_factoring_2026_11_28/hyperbola_recurrence.py
```

This construction closes quotient enumeration as the immediate blocker. The highest-value remaining question is whether the incomplete lower-row sum admits a transform that evaluates the signed contrast without materialising its $\Theta(\sqrt N)$ exceptional structure. Such a transform must do more than group equal Hensel slopes, enumerate gcd-bearing rows, or build the interval product from individual leaves. The one-sided gap relaxation remains relevant because exact arbitrary affine interval counts are already #P-hard.
