# The binary spectrum of scaled first-quarter parity

Let $N=pq$ for distinct odd primes, $m=\lfloor N/4\rfloor$, and $I=[1,m]$. At each unit scale $c$, let $Q(c)$ be the parity of the number of solutions of $ab\equiv c^2\bmod N$ in $I^2$. Swapping $a,b$ leaves just the diagonal roots in the parity. At $c=1$ this is the fixed inverse-intersection bit. At variable $c$ it gives the scaled root-parity oracle. Generalized Lehmer estimates concern the distribution of modular inverses in arithmetic progressions. Here the target is the exact parity for one input. [Swap identity and the scaled oracle](literature-novelty-audit.md#the-scaled-quarter-bit-has-a-direct-precedent) · [Shparlinski on generalized Lehmer counts](https://arxiv.org/abs/math/0607414)

**With $Q(c)=0$ on nonunits, its additive period of $N$ binary values has linear complexity exactly $(p-1)(q-1)$.** In particular, a binary linear recurrence generating all the values in ordinary scale order needs that many previous positions. The minimal characteristic polynomial is the reduction of $\Phi_N$ modulo two.

Take the root $u\equiv1\bmod p,\ u\equiv-1\bmod q$. Write $g(c)=1$ when $c$ or $-c$ has its representative in $I$. The four roots of a unit square give $Q(c)=g(c)+g(uc)$ over $\mathbf F_2$. This formula also gives zero at nonunits since $uc=\pm c$ there.

For $z^N=1$ over $\overline{\mathbf F}_2$, put $G(z)=\sum_{j=1}^m(z^j+z^{-j})$. The transform of $Q$ is $G(z)+G(z^u)$, since $u^{-1}=u$. When $z\ne1$, the fourth power of $\sum_{j=1}^m z^j$ is $(z^4+z^{4m+4})/(1+z^4)$. Adding its value at $z^{-1}$, in both cases $4m=N-1,N-3$, gives
$$
G(z)^4=\frac{z^2+z+1}{(z+1)^2}=1+\frac1{z+z^{-1}}.
$$
Thus the transform vanishes precisely when $z^u+z^{-u}=z+z^{-1}$. The roots of the quadratic $X^2+(z+z^{-1})X+1$ are $z,z^{-1}$, so this happens precisely when $z^u=z^{\pm1}$. Together with $z=1$, these are exactly the phases of order dividing $p$ or $q$. Every primitive phase survives. Since $X^N-1$ is separable, a recurrence polynomial must vanish at every surviving phase, and their product polynomial suffices. This is the usual finite-field Fourier criterion for periodic linear complexity. [Massey and Serconek, §§2–4](https://www.isiweb.ee.ethz.ch/papers/arch/mass-inspec-1996-2.pdf)

## At the fixed scale

In the ordinary two-dimensional additive Fourier expansion of the count in $I^2$ at $c=1$, symmetry pairs frequencies $(h,k)$ with $(k,h)$. In characteristic two only the diagonal remains. For a phase $z^N=1$, its term is
$$
\left(\sum_{a\in I}z^{-a}\right)^2
  \sum_{t\in(\mathbf Z/N)^\times}z^{t+t^{-1}}.
$$
Pairing $t$ with $t^{-1}$ reduces the second factor to $\sum_{r=\pm1,\pm u}z^{2r}$. At a primitive phase, writing $z=xy$ with $x,y$ of orders $p,q$ gives $(x^2+x^{-2})(y^2+y^{-2})\ne0$. At every imprimitive phase one factor is zero. The geometric sum over $I$ is nonzero at every primitive phase because $0<m<N$. Thus precisely $\varphi(N)$ diagonal terms survive even in this fixed-scale expansion. Their sum is a single bit. This calculation leaves open whether they can be summed implicitly.

## Arbitrary values at nonunit scales

Even if only the unit-scale values are prescribed, every extension has nearly $\varphi(N)$ surviving primitive frequencies as both primes grow. To see this, write a primitive phase as $z=xy$, with $x,y$ nontrivial $p$-th and $q$-th roots respectively. Put $S=x+x^{-1}$ and $T=y+y^{-1}$. Since $z^u=x/y$, the fourth power of the transform simplifies to
$$
\frac1{xy+(xy)^{-1}}+\frac1{x/y+y/x}=\frac{ST}{(S+T)^2}.
$$
The denominators are nonzero because $x$ and $y$ have different prime orders. A change of the sequence at multiples of $p$ contributes a function of $y$ alone. At multiples of $q$ it contributes a function of $x$ alone. Their fourth powers still give a row term plus a column term.

Partition the $x$'s into inverse pairs and take one representative of each, then take their inverses for a second set. Do the same for $y$. On each of the resulting four rectangles of size $a=(p-1)/2$ by $b=(q-1)/2$, all $S$'s are distinct and all $T$'s are distinct. If two distinct rows both vanish at a column, then the sum of their two rational functions of $T$ equals a constant, since the column term cancels. The two functions have distinct double poles at the row parameters, with nonzero leading coefficients. Clearing denominators gives a nonzero polynomial of degree at most four. A pair of rows therefore shares at most four zero columns. If the columns have $z_j$ zeros and $Z=\sum_j z_j$, then
$$
Z^2/b-Z\le\sum_j z_j(z_j-1)\le4a(a-1).
$$
There are at most $b+2a\sqrt b$ zeros in each rectangle, hence at most the fraction $1/a+2/\sqrt b$ of all primitive frequencies can vanish. This includes assignments at nonunits that depend on the factorization.

These bounds concern exact linear recurrences or exact Fourier representations of the full scale sequence. Evaluation at the single fixed scale $c=1$, or by a nonlinear algorithm, remains open. The checker verifies the exact polynomial gcd on 250 semiprimes, directly counts 928 inverse boxes, and checks the four-rectangle bound on 30 explicit nonunit extensions. [Reproducible checker](check_quarter_binary_spectrum.py)
