# An unpaired linear row forces an integer singleton

**12 December 2026. Unconditional under the stated identity.** This is the
other case behind the [five-row cubic construction](cubic-five.md).
It extends the search for [cycle shortcuts](cycle-shortcuts.md) to a
configuration of cubics with repeated roots.

Suppose five distinct integer offsets give one linear row and four
cubic rows on a polynomial base curve. Assume the root of the linear
row is the unique odd root of the product, and is odd in no other row.
Thus the four full rows have even total multiplicity at every finite
root. At an integral bucket $x$ and integer $N$, assume a nonzero
square specialisation and $\gcd(2\prod(x+i),N)=1$ on the five labels.
Then one additional **integer** offset between the extreme selected
offsets already gives a square. The proof does not assume minimality.

## The forced pattern

If the linear row is at $h$, set $z=x+h$, $v=z^2-N$.
This linear coordinate is a parameter. A row at $h+j$ becomes
$v+2jz(v)+j^2$ with $z$ cubic. Connect two of the four full rows when
they meet with odd orders in both. Such a point requires $v=ij$ for
relative labels $i,j$, so there are no parallel edges. At most two rows
meet at any point. Each vertex has degree one or three, counting the
distinct odd roots of its cubic.

The sum of the three roots with multiplicities is common to all full
rows by Viète. Two adjacent degree-one vertices would have the same
odd root and the same remaining double root by this sum. That would
give two common roots, unless both are triple at the first one.
In that case their monic cubics coincide, impossible since the coefficient
of $v$ after monic normalisation distinguishes the labels. If two
vertices have degree three, both remaining vertices have degree at least
two and the graph is complete. In a complete graph the sum for label $i$
would be $i(L-i)$ where $L$ is the sum of all labels. A quadratic cannot
take the same value at four distinct integers. Thus the graph is a star.

Let the centre be $h+k$ and normalise by $X=z/k$, $T=v/k^2$. The full
labels relative to $h$, in units of $k$, are $1,a,b,c$. Write
$$
T+2X+1=4q(T-a)(T-b)(T-c).
$$
For leaf $a$, division by $T-a$ leaves
$4qa(T-b)(T-c)+1-a$. Its discriminant must vanish, giving
$q a(b-c)^2=1-a$ and its cyclic variants. Subtract two equations and
divide by the difference of the labels to obtain
$q(c^2-ab)+1=0$. Repeating gives $a+b+c=0$. Substitution gives
$$
K=abc,\quad ab+bc+ca=-3K,\quad q=-1/(3K),\qquad
X=-2T^3/(3K)+3T/2+1/6 .
$$
Here $K>0$ since $ab+bc+ca=-(a^2+b^2+c^2)/2$.

The full product has square class $K$ by its leading coefficient.
Thus $KT$ is a square at the input, and the normalised row
$$
T-\tfrac23 X+\tfrac19=4T^3/(9K)
$$
is a square. The corresponding offset is $h-k/3$. It lies between the
extremes. Indeed the two negative leaves in ratio $\rho>0$ have values
$a=-(1+\rho+\rho^2)/(3\rho(1+\rho))$ and $\rho a$, both below $-1/3$.
Neither equals the new label.

## Why the offset is integral

Suppose $3\nmid k$. Then $a,b,c$ are 3-integral. Since
$a^2+ab+b^2=3abc$, reduction modulo 3 gives $a=b=c\bmod3$.
They cannot all be multiples of 3. If the minimum valuation is $m\ge1$,
divide $a,b$ by $3^m$. At least one of the resulting pair is a unit.
Their quadratic form has valuation at most one, since it is
$(a-b)^2+3ab$ in the scaled variables. The original left side has
valuation at most $2m+1$, while the right has at least $3m+1$.

All three are therefore units. Now $a^2+ab+b^2\equiv3\bmod9$, giving
$K\equiv1\bmod3$ and hence all three leaves are 1 modulo 3.
Expanding their product using their sum zero gives $K\equiv7\bmod9$.
At the input $T,X$ are 3-integral. From
$6X=-4T^3/K+9T+1$ we get $T\equiv1\bmod3$. Thus $T^3\equiv1\bmod9$
and $6X\equiv3\bmod9$, giving $X\equiv-1\bmod3$.
Then $3$ divides both $N=k^2(X^2-T)$ and $x+h+k=k(X+1)$, contrary
to the unit assumption.

## A split with a redundant witness

Take $a=-7/18$, $b=-7/9$, $c=7/6$, $k=-486$, $h=1$. At
$$
C=16n^6-189n^2-81,\quad x=C-1,\quad N=C^2-61236n^2
$$
the selected offsets are $1,-485,190,379,-566$. For $n=160$ they
give a minimal unit split of the 96-bit semiprime
$$
72\,057\,591\,440\,288\,252\,244\,658\,745\,761
=268\,435\,156\,249\,681\cdot268\,435\,746\,073\,681 .
$$
Offset 163 already has row $(72n^3)^2$.
The [checker](check_cubic_five.py) verifies the polynomial identity and
the two prime certificates, all subsets and both gcds at this parameter.
A singleton need not be a useful unit split in the general statement.
