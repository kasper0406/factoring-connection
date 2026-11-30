# Extending the reciprocity sign to a square leading coefficient

A fixed odd square leading coefficient preserves the public splitting label for a family of nonmonic cubics. The local formula below handles the pole of the cubic generator, including primitive rows whose algebraic norm numerator has no factor of the leading prime. The implementation uses $L=31^2$. [Builder and local checks](square_leading_sign.py) · [PARI records](../raw/smoothenum/square_leading_local_checks.jsonl)

Let $f(x)=Lx^3+c_2x^2+c_1x+c_0$ be irreducible, $f(m)=N$, $N\equiv1\pmod4$, and $\gcd(c_2N,L)=1$. Write $\theta$ for a root, and $z=L\theta$ for an integral generator with monic polynomial $z^3+c_2z^2+Lc_1z+L^2c_0$. The test uses the fractional elements $\delta=m-\theta$, $\alpha=a-b\theta$ and the rational image $a-bm$. As before $\delta$ must be totally positive and the participating rows coprime to the distinguished primes over $N$. The builder uses centered base-$m$ digits with $m=\lfloor(N/L)^{1/3}\rfloor$. It imposes $-f(m-x)\equiv x^3+2x^2+x-N\pmod8$ with the two bounded rotations. This is possible since $L\equiv1\pmod8$. A further shift of a rotation coefficient by 8 avoids $31\mid c_2$. The construction checks total positivity via positive coefficients of $f(m+t)$ for $t\ge0$. At 2 the same inert-prime and unit argument applies as in the monic case. [Monic proof](cubic-reciprocity-sign.md)

## Local contribution at the leading prime

Put $\ell=31$ and $l=v_\ell(L)=2$. The rightmost edge of the Newton polygon of $f$ at $\ell$ goes from $(2,0)$ to $(3,l)$. There is precisely one degree-one, unramified place with $v_\ell(\theta)=-l$. Equivalently the monic polynomial of $z$ has the simple root $-c_2\bmod\ell$, which lifts to $\mathbf Q_\ell$ by Hensel. At all remaining places $\theta$ is integral. At each such integral place $\delta$ is a unit, since otherwise $f(m)\equiv0\pmod\ell$. At the pole $L\delta=Lm-z$ is a unit with residue $c_2$. Because $L$ is a known rational square, this unit represents the local square class of $\delta$. These statements control the extra support from $\operatorname{Norm}\delta=N/L$.

For a primitive row put $F=L a^3+c_2a^2b+c_1ab^2+c_0b^3$, $v=v_\ell(|F|)$ and $I=\mathbf 1_{(c_2/\ell)=-1}$. Since $\operatorname{Norm}\alpha=F/L$, the sum of the valuations of $\alpha$ over $\ell$ weighted by residue degree is $v-l$. The contribution at $\ell$ to the algebraic negative-character count is

$$
T_{\ell}(a,b)=
\begin{cases}
v\,\mathbf 1_{((m-a/b)/\ell)=-1}-l I,&\ell\nmid b,\\
(v-l) I,&\ell\mid b .
\end{cases}
$$

In the first case $\alpha$ has pole valuation $-l$ and the remaining places account for the weighted sum $v$. Wherever $\alpha$ vanishes among those places, $\theta$ reduces to the rational residue $a/b$. Thus the same weighted-norm argument used for the monic polynomial applies to this part. When $v=0$ the first term is zero even if $m=a/b\bmod\ell$. In the second case every integral place is a unit for $\alpha$ by primitivity, so its entire norm valuation $v-l$ comes from the pole. In particular a cancellation when $v_\ell(b)=l$ is already captured by the integer $v$. Negative counts express valuations of fractional elements.

At odd primes away from 31, use the monic formula with the same numerator $F$. Add $T_{31}$ to the total for *every* primitive row, including when $31\nmid F$. The rational weight $U$ is unchanged. The bit $(U-T)/2\bmod2$ satisfies the same theorem on exact dependencies by global Hilbert reciprocity. If an integer representation uses the monic row $La-bz$ instead, the product of $k$ primitive rows acquires a square multiplier $L^k=(31^k)^2$. Its root and the corresponding rational root each acquire the common factor $31^k$ up to sign, which leaves the relative Jacobi symbol and the split unchanged. Rows with $b=0$ representing free primes are literal scalar elements. One must use the native normalization and parity checks consistently.

For a free scalar $s\ne31$ at a completely split unramified prime $s$, the algebraic weight is the count of finite roots $r$ of $f\bmod s$ with $((m-r)/s)=-1$. Its pole valuation at 31 is zero. If a free scalar 31 is admitted and the field is unramified and completely split there, its weight is the sum over the two distinct finite roots modulo 31 plus $I$ from the pole. In both cases $U=\mathbf 1_{(s/N)=-1}$. The argument extends to a known odd square $L$ with multiple prime divisors by adding one analogous correction per divisor; at the pole the correct unit character is that of $L\delta$, and $L$ is square globally.

## Independent audit at 31

For 12 generated 64-bit Blum semiprimes and two supplementary inputs selected to exercise ramification, PARI independently decomposed 31 in the maximal order of the monic cubic field. It evaluated $\delta$ and the relevant unit residue character at every local place, and computed the valuations of $a-b\theta$ on 3,822 primitive rows with $v_{31}(b)=0,1,2,3$. This included 28 cancellations of positive valuation at the pole and 30 rows with nonzero finite-place valuations. Across 330,584 pairs with even summed valuations at each place, the half-weights of the public formula agreed modulo 2 with the half-weights built from exact prime-ideal valuations and residue-field characters. These are local checks. The first twelve fields exhibited the two unramified splitting patterns (three linear places, or one linear and one quadratic place). The two supplementary inputs had a ramified finite branch, one of each residue-character sign.

~~~sh
python3 -B experiments/polylog_factoring_2026_11_30/square_leading_sign.py --gp gp
~~~
