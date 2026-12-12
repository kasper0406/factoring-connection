# A unique five-row dependency in a window of 150

**Unconditional.** For all but $O(\log W)$ integers $600\le w\le W$, the 150 positive shifts at the floor square root of the following $N$ have **exactly one nonempty square subproduct**. It uses five rows. A positive proportion give proper unit splits on those five rows. Yet one of the other 145 shifts already gives a factor by gcd.

## Construction and independent inputs

Put
$$
x=4w^2+43w-30,\quad N=x^2+4800w=(4w+3)(4w^3+83w^2+340w+300)=FG .
$$

Since $4800w<2x+1$, $x=\lfloor\sqrt N\rfloor$. For a supplied integer, recover $w=(N-x^2)/4800$ and check the formula, lower bound and integrality. No factor is needed. This is the shifted construction in the [six-cycle note](shifted-cycles.md#how-to-find-the-cycle) with $k=40/3$, $2h=k+1$ so $3T=-2T$, seed $(2,4/3)$ and scale 60 on offsets. Independently of this derivation, direct substitution gives the following identities.

| Offset | $(x+v)^2-N$ |
|---:|---|
| 120 | $240(w+2)(4w+15)$ |
| 80 | $160(w+2)(4w+5)$ |
| 75 | $75(2w+3)(4w+5)$ |
| 96 | $384(w+3)(2w+3)$ |
| 150 | $300(w+3)(4w+15)$ |

For $A=\prod_v(x+v)$ over these five rows, their product of residuals equals $B^2$ where
$$
 B=576000(w+2)(4w+15)(4w+5)(2w+3)(w+3).
$$

Polynomial division gives $F\mid A-B$ and $G\mid A+B$. At $\gcd(2A,N)=1$ these are exactly the positive gcds with $N$. The resultant of $N,2A$ has prime support $2,3,5,7$ with respectively $1,1,3,6$ admissible residues. Hence the unit proportion is $3/35$. As $N$ increases with leading term $16w^4$, the number of distinct inputs in $[X,2X)$ with a unique dependency and unit split is
$$
\frac{3}{35}(2^{1/4}-1)(X/16)^{1/4}+O(\log X).
$$
This has the exponent of the [conditional upper bound](../../relation-bounds.tex) already at weight five. Its density among all integers tends to zero.

## Why the whole window has nullity one

For $1\le i\le150$ put $R_i=8iw^2+(86i-4800)w+i(i-60)$. Each has nonzero discriminant. Two distinct rows can have a common root only at $w=-ij/4800$ by subtracting and substituting. Testing
$$
8(ij)^2-86\cdot4800ij+4800^2(i+j-60)=0
$$
for $1\le i<j\le150$ leaves exactly the consecutive pairs of the displayed cycle, including the closing edge. The checker independently factors every row over $\mathbb Q$.

If a square subset uses any outside row $i$, every prime occurring to odd order in $R_i(w)$ divides some nonzero resultant $\operatorname{Res}(R_i,R_j)$ for $j\ne i$. Thus $R_i(w)=du^2$ for a fixed finite set of positive squarefree $d$. For $R_i=aw^2+bw+c$ this gives
$$
(2aw+b)^2-4adu^2=b^2-4ac\ne0 .
$$
Each such equation has $O(\log W)$ solutions by factorisation or the [fixed-norm argument](README.md#stronger-density-statement). The finite union over outside rows suffices regardless of subset size. Within the cycle every proper nonempty subset cuts at least two distinct linear factors, giving another $O(\log W)$ exceptions by the [two-edge proof](shifted-cycles.md#density-and-minimality). This proves uniqueness. All rows are positive, so this also identifies the kernel over $\mathbb F_2$ of the valuation parity matrix.

## An earlier factor and an independent check

The unit condition applies only to the five rows. In the full window,
$$
x+60=(w+10)F,\qquad 1<F\le\gcd(x+60,N)\le x+60<N.
$$
This offset exposes a factor even without recovering $w$. The [general cycle argument](cycle-shortcuts.md) explains why. For $w=661$ the input $3154452682729=2647\cdot1191708607$ is a semiprime. The 150 rows have rank 149 and the gcd at 60 gives 2647. At $w=637$ there is an extra dependency on $6,21,29,112$, illustrating why the exceptional set matters.

[Exact checker](check_five.py) · [Recorded output](five-checks.txt). These examples do not imply infinitely many semiprimes. A stronger objective would require every row in the search window to be a unit as well as ruling out shorter dependencies.
