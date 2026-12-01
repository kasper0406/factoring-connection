# Can the prime-square test improve number-field sieving?

The [weighted factor-sum search](variable-modulus-sum.md) finds an exact witness for almost all balanced pairs in its specified distribution. Its $N^{1/6+o(1)}$ cost is asymptotically higher than every $L_N[1/3,c]$ with fixed $c>0$. Google's November 2026 paper states an unconditional zero-error expected bound $L_N[1/3,105]$ for a single general input, using the title notation $L_N[1/3,O(1)]$. Its separate *Fan Factories* paper reports a heuristic marginal cost of $L_N[1/3,1.793]$ for each additional input given precomputation costing one GNFS factorization. The classic single-input GNFS estimate is heuristic $L_N[1/3,(64/9)^{1/3}]$, about $1.923$, or about $1.902$ in Coppersmith's multiple-field variant. We checked the authors' statements. [Google Research](https://github.com/google-research/google-research/blob/master/cogentic_research_papers/integer_factorization/README.md) · [Fan Factories, abstract](https://storage.googleapis.com/deepmind-media/papers/Fan_Factories_Multiple_Number_Fields_in_Factorization_Factories_and_Batch_NFS.pdf) · [Classical NFS analysis](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1993e/art.pdf)

NFS gets its exponent from producing many compatible *relations*. Degree selection makes the rational and algebraic norms of typical candidates $L_N[2/3,O(1)]$ in magnitude. A relation is available when they factor over the respective small prime and prime-ideal bases, with the usual sign, bad-prime and character bookkeeping. The classical analysis models the corresponding smoothness rates. The sieve marks entire progressions with one small prime at a time. Sparse linear algebra combines the surviving rows into a square congruence modulo $N$, from which a nontrivial square congruence gives a gcd split. The unknown $p,q$ need never occur on a list of candidates. In the weighted search the key test was a congruence specific to the true $p+tq$, modulo a factor of $N$. It provides no such identity for the smoothness of an arbitrary sieve value. [Buhler, Lenstra and Pomerance, §§2–8, 11](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1993e/art.pdf)

## When a whole root class supplies a square

Write $f(x)=F(x,1)$. A prime $\ell$ divides $F(a,b)$ on a residue class $a/b=r\pmod\ell$ with $\ell\nmid b$. For the entire class to give a second factor of $\ell$, Taylor expansion at $r$ shows that both $\ell^2\mid f(r)$ and $\ell\mid f'(r)$ are necessary and sufficient. An ordinary simple root has precisely one successful lift among its $\ell$ lifts. This extra digit is already part of NFS prime-power root optimization. [Bai, Brent and Thomé](https://eprint.iacr.org/2012/691.pdf) · [Barbulescu and Lachand on Murphy's alpha](https://arxiv.org/abs/1403.0184)

There is an exact test that rules out the whole-class gain on many polynomials. Translate $f$ by $r$ and subtract $f(r)$ to get $x h(x)$. If $\ell^2\mid f(r)$, the discriminants agree modulo $\ell^2$, since the discriminant is an integer polynomial in the coefficients and is translation-invariant. Also
$$
\operatorname{disc}(x h)=h(0)^2\operatorname{disc}(h)=f'(r)^2\operatorname{disc}(h).
$$
Thus $\ell^2\mid\operatorname{disc}(f)$ whenever an entire class supplies two factors. The reciprocal-polynomial chart covers the projective class at infinity. The project's CADO quartic has discriminant
$$
-2^8\cdot3\cdot5\cdot7\cdot24533\cdot1113812582551\cdot53566460161128417037\cdot3302626381587952853657.
$$
The [checker](check_nfs_prime_square.py) verifies the integer identity and primality of every displayed odd factor. No odd prime gives this whole-class gain on the original quartic. Ordinary prime-square sieve hits still occur.

## Trying the idea on an actual sieve

For the original pair $(f,g)$, replace $f$ by $h=f+(ux+v)g$. This preserves the common root with $g$ modulo $N$. Fix $\ell=11$ and choose an affine root class $r$ with $g(r)$ invertible modulo 11. Put
$$
 w=-f(r)/g(r)\pmod{121},\qquad
 u=-(f'(r)+w g'(r))/g(r)\pmod{11},\qquad v=w-ur\pmod{121}.
$$
The centered representatives give a short rotation. The resulting quartic has $121\mid H(a,b)$ for **every** primitive pair in its assigned class. We checked the common root, irreducibility, content and lifts for all ten eligible classes. A class lookup takes one remainder once the row $b$ is fixed. Each eligible row can therefore receive one guaranteed prime square with one algebraic norm test. Using multiple fields with a shared rational side and modifying polynomials to improve prime-power roots are established techniques. We examined the gain from choosing a field by this particular class. [Murphy](https://maths-people.anu.edu.au/brent/pd/Murphy-thesis.pdf) · [Fan Factories](https://storage.googleapis.com/deepmind-media/papers/Fan_Factories_Multiple_Number_Fields_in_Factorization_Factories_and_Batch_NFS.pdf)

We reused the [archived 61-digit input and polynomial](../raw/smoothenum/c61.poly), with rational and algebraic smoothness bounds 78,682 and 111,342. We used every primitive pair in the specified boxes with $1\le b\le64$. Fully smooth means both integer norms passed exact smoothness tests. We omitted the large-prime variant and did not assemble a multiple-field matrix or time a full factorization. The checker computes all field assignments for comparison. A selectable rule would evaluate only its chosen field for each row. Smoothness is verified by a primorial remainder tree: for $v>0$ and $P=\prod_{p\le B}p$, $v$ is $B$-smooth exactly when $P^{\operatorname{bitlength}(v)}\equiv0\pmod v$. [Bernstein's batch smoothness notes](https://swc-math.github.io/aws/2006/06BernsteinNotes.pdf)

**One rotation.** The auxiliary for $r=0$ is $f+(x-27)g$. The neighbor $f+(x-16)g$ agrees modulo 11 at every argument, but none of its eleven lifts above zero succeeds modulo 121. In the inner box $-8192\le a<8192$, the original, forced and neighboring polynomials produced 86, 29 and 24 fully smooth pairs, respectively. In the disjoint strips $-40960\le a<-8192$ and $8192\le a<40960$, they produced 227, 97 and 98. Restricting the auxiliary to the 4,395 rational-smooth original misses on the chosen line produced 11 more smooth pairs for the forced field and 18 for its neighbor. On the outer strips the mean log size removed by 11 increased from 0.604 to 1.197 bits when replacing the original by the forced polynomial. The mean size left after *all* primes through 97 increased from 64.275 to 68.083 bits. A local gain can coexist with a less favorable distribution of remaining factors.

**Selecting among ten rotations.** The following counts use identical eligible rational-smooth rows for each comparison. The nonmatching reference is the exact mean over the other nine fields on each row. The best fixed auxiliary is selected in hindsight for each region.

| Region | Eligible rows | Mean nonmatching choice | Best fixed auxiliary | Class-selected auxiliary | Original CADO polynomial |
|---|---:|---:|---:|---:|---:|
| Inner box | 11,044 | 24.44 | 44 | 56 | 75 |
| Outer strips | 44,515 | 63.44 | 135 | 163 | 196 |

Of the 163 outer hits in class-selected fields, 162 occurred at positions missed by the original. A second algebraic test would incur extra work. Ideals from different fields need their own matrix columns and square-root bookkeeping. The outer strips were first used to check the one-rotation rule. The ten-way comparison there is exploratory.

## Keeping CADO's polynomial as the default

We tested a mixed rule on a third region after fixing the rule and coordinates. On the inner box alone, for each eligible residue compare the original quartic with its matching auxiliary. On each rational-smooth row remove all prime factors up to 97 from each absolute algebraic norm. Switch the residue to its auxiliary precisely when its mean remaining log norm is lower; keep the original in ties, the projective class and the ineligible rational-root class. This training score does not look at the final algebraic smoothness labels. It chose classes 0, 2, 4, 6, 7, 8, 9 and 10. The resulting table is fixed. On a new row the selector needs only its residue and evaluates one algebraic norm.

The untouched test comprised $-106496\le a<-40960$ and $40960\le a<106496$, still with $1\le b\le64$. All alternatives in the comparison saw the same 112,014 rational-smooth rows. Of these, 88,767 were eligible for auxiliary selection and 71,167 were switched. The test counts are exact.

| Selection on the untouched region | Fully smooth pairs |
|---|---:|
| Strongest single auxiliary used everywhere, selected in hindsight | 189 |
| Same assignment counts, shuffled over eligible rows (exact expectation) | 175.84 |
| Original optimized CADO polynomial on every row | 276 |
| Mixed residue table with the original as default | **316** |

The mixed rule lost 148 of the original hits and gained 188 new positions, a net gain of 40 or **14.5%** at one algebraic norm test per rational-smooth row. For the shuffled reference, ineligible rows retain the original field. On eligible rows, summing each field's exact hit count times its assignment fraction gives the expected count. The checker actually evaluates all the alternatives to establish these comparisons.

The input integer, rational side and primary polynomial are shared by the training and test boxes. This is a finite comparison on new coordinates of one input. The mixed strategy uses nine algebraic polynomials. A practical comparison would have to charge for obtaining and scoring those polynomials, finding the rational-smooth rows, ideal factor bases, filtering and the rank and cost of the joint matrix. Ordinary NFS can sieve both sides before exact cofactor tests. The row counts alone therefore establish neither an end-to-end speedup nor a new constant in $L$-notation.

## Asymptotic interpretation

For a norm of size $Y$ and smoothness bound $B$, set $u=\log Y/\log B$. Even granting a free square $\ell^2$ for $\ell\le B$ reduces $u$ by at most two. Under the usual smooth-cofactor model, the boost in smoothness probability for large $u$ is at most $(C u\log u)^2$. On the NFS scale this is $L_N[1/3,o(1)]$. A fixed number of these gains alone cannot lower the leading constant. This is a statement about the modeled benefit of stripping those divisors, independent of any separate algorithmic savings from sharing work across fields. Changing the leading constant through smoothness alone would require savings that accumulate to a positive fraction of the log norm on enough individual rows. The repo already tested two-sided special-prime sieving; its earlier lattice-cost argument has explicit assumptions about conditional cofactor randomness and the cost of finding nonempty lattices. [Prior repo analysis, §§3.2 and 4](../../notes/smoothenum_results.md) · [Root properties and smoothness](https://arxiv.org/abs/1403.0184)

## Reproduction

From the repository root with Python, python-flint and gmpy2 installed:

```sh
python experiments/polylog_factoring_2026_11_29/check_nfs_prime_square.py experiments/raw/smoothenum/c61.poly
python experiments/polylog_factoring_2026_11_29/check_nfs_prime_square.py experiments/raw/smoothenum/c61.poly --holdout
python experiments/polylog_factoring_2026_11_29/check_nfs_prime_square.py experiments/raw/smoothenum/c61.poly --routing
```

In a sparse checkout the input can instead be piped from `git show HEAD:experiments/raw/smoothenum/c61.poly` with `-` in place of the input path.
