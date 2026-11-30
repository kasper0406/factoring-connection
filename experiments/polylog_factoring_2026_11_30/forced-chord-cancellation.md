# Can an identity manufacture a useful square before either side is smooth?

Independent representations of a prescribed cofactor split 17 of 24 fresh small semiprimes. We proved a counting bound on locating such representations in short windows. It rules out a subexponential fixed-menu window search on a positive proportion of balanced inputs. The other constructions below explain why it is so easy to force large cofactors to recur without getting a useful second root. [Frozen experiments](forced-chords-protocol.md) · [Chord checks](check_forced_chords.py) · [Chord data](../raw/smoothenum/forced_chords.jsonl)

## Getting two genuinely independent roots

For a prescribed prime d and a small multiplier k, search for primitive positive solutions of x²+d y²=kN. Each supplies a root x/y of −d modulo N when y is a unit. Two roots differing by more than a global sign yield a proper divisor. The same d can occur with different multipliers. Viewed as square relations, x²−kN=−dy² deliberately leaves the same prime cofactor d in every row. The experiment used d=257, 263, 269 or 271, so this cofactor is above the illustrative cutoff of 256. The principle of factoring by two representations is classical. McKee's treatment of Euler's method uses a different algorithm with an ordinary power-of-N runtime. Our question concerns finding representations with substantially less work than ordinary enumeration. [McKee, *Turning Euler's Factoring Method into a Factoring Algorithm*](https://doi.org/10.1112/blms/28.4.351)

For each d and 1≤k≤32, scan the positive x in the roots of x²≡kN modulo d up to √(kN−d). Check whether the remaining quotient is an integer square. In the example N=989,449, the equations 419²+271·169²=8N and 2,830²+271·103²=11N gave root classes represented by 269,315 and 240,185. Their difference has gcd 971 with N. Neither representation was obtained by transporting the other. All coordinates were generated using N alone.

| Input bits (six fresh targets per size) | Candidate x values, complete scans | Primitive unit representations | Inputs split | Inputs split using only the first 64 x in each residue class |
| --- | ---: | ---: | ---: | ---: |
| 20 | 10,584 | 18 | 4 | 4 |
| 24 | 41,292 | 24 | 4 | 4 |
| 28 | 169,653 | 20 | 3 | 3 |
| 32 | 635,140 | 47 | 6 | 0 |

The complete searches tested 856,669 x values. A second implementation enumerated y independently and verified every one of the 109 representations, every saved root and all 17 first-split certificates. No incidental nonunit gcd supplied a factor in this cohort. These are work counts for complete scans on small synthetic targets, with no wall-clock or scaling claim. As a follow-up diagnostic, five windows centered at fractions 0, 1/4, 1/2, 3/4 and 1 of √(kN), each of radius 16d, recovered 3 of the 6 splits at 32 bits. The next bound includes those centers. [Independent search](check_independent_norms.py) · [Second enumerator and diagnostics](verify_independent_norms.py) · [Raw representations and divisors](../raw/smoothenum/independent_norm_splits.jsonl)

### A counting limit for that search

Fix a size interval X≤N≤2X. Allow M positive integer labels d, multipliers 1≤k≤K, and at most J centers λ∈[0,1] for each (d,k). Menus and centers may depend on X, and a method may select among them after seeing N. For T≥1 consider all positive integer points

$$x^2+d y^2=kN,\qquad |x-λ\sqrt{kN}|\le T d.$$

**Bound.** At most O(MJ√T K^{7/4} X^{3/4}) target integers in the interval have even one such point. The implied constant is absolute and the bound is independent of the magnitudes of the labels d. It charges no work for finding roots modulo d. The first T positions in every modular root progression are included by λ=0.

For fixed d,k,λ set H=√(2kX), so x≤H and y≤H/√d. If λ≤1/2, fix y. The function x−λ√(x²+d y²) increases with derivative at least 1/2. The admissible x therefore lie in an interval of length at most 4Td. Combining this with x≤H and using min(a,b)≤√(ab) gives O(√T H^{3/2}) pairs after summing over y. The integer rounding term is absorbed since T,d≥1. If λ≥1/2, squaring the window inequality in factored form gives |(1−λ²)x²−λ² d y²|≤2TdH. At fixed x the possible y² occupy an interval of length at most 16TH. It contains O(1+√(TH)) positive squares, again giving O(√T H^{3/2}) pairs. Each pair fixes N. Summing k^{3/4} through K and taking the union over labels and centers proves the claim.

When M,J,K,T are all X^{o(1)}, the bound is X^{3/4+o(1)}. There are ≫X/(log X)² balanced Blum semiprimes in this interval, by taking both primes in a fixed subinterval of [√X,√(2X)] and applying the prime number theorem in the progression 3 modulo 4. Thus the covered proportion tends to zero even before requiring two different root classes. This excludes an exponent improvement by widening this fixed-menu scan within a subexponential budget. An input-dependent arithmetic rule that directly locates a remote representation, or chooses a label outside any such fixed menu, lies beyond the bound. Cornacchia's usual reduction illustrates how to locate a representation when a suitable modular square root is *already supplied*. Supplying the second root class cheaply remains the missing step. [Cornacchia input in the SQIsign specification](https://sqisign.org/spec/sqisign-20230601.pdf)

## Elliptic chords give three algebraic rows for free

Let N=pq be odd and squarefree, and take a monic separable cubic f with f(0)=N. Shifting the variable gives the equivalent construction at any known m with f(m)=N. On y²=f(x) let the nonvertical line y=H(x) cut the curve at rational abscissas r,s,z, counted with multiplicity. Then f(x)−H(x)²=(x−r)(x−s)(x−z). At an algebraic root θ of f and at the rational evaluation point 0 this gives

$$
(r-θ)(s-θ)(z-θ)=H(θ)^2,\qquad rsz=H(0)^2-N.
$$

The first identity removes the need to factor the three algebraic norms. The second identifies the remaining rational product with an ordinary quadratic residue of the form c²−N. Rational abscissas and lines are allowed when the denominators used in specialization are units modulo N. For H(0)=u/v, clearing v² gives the binary norm u²−Nv². The chord law and the square class of x−θ in elliptic two-descent are classical. The project previously tested higher-degree sieve rows and equality of square classes among continued-fraction residuals. The question here is whether one can deliberately close *both* sides using intersecting chords. [Schaefer on two-descent](https://doi.org/10.1006/jnth.1995.1044) · [Earlier quadratic-row experiment](extra-sieve-relations.md) · [Earlier two-row search](equation-pair-results.md)

## Two chords through the same point

Take two distinct lines H,G through the same finite point at x=z. Their remaining abscissas are t,w and r,s respectively. Write a=tw and b=rs. If ab=S² in the rationals, the six rational rows have product (zS)². Large cofactors can occur to odd powers in the individual rows. Write H−G=k(x−z). Cancellation of x−z in the two cubic identities gives

$$
k(H+G)=(t+w-r-s)x+b-a.
$$

Combining this with f(0)=N gives the stronger identity

$$
U=\frac{k^2z-a-b-2S}{2k},\qquad V=\frac{k^2z-a-b+2S}{2k},\qquad UV=N.
$$

Indeed 4k²N=(k²z−a−b)²−4ab. Put X=H(0)G(0) and Y=zS. For the gcd conclusion assume that all displayed rationals are defined modulo N and k,z,S are units. At a prime dividing U, substitute k²z=a+b+2S into X=((b−a)²−k⁴z²)/(4k²) to obtain X=−Y. At a prime dividing V the other sign gives X=Y. The two residues U,V cannot both vanish at an odd prime divisor of N since V−U=2S/k is a unit. Consequently gcd(X−Y,N)=gcd(V,N) and gcd(X+Y,N)=gcd(U,N), with rational gcd arguments reduced modulo N. This covers tangents as repeated intersections. A rational factorization such as U=3, V=N/3 is easy to construct for any N. Productive parameters put different prime divisors of N into the two numerators.

**A genuine split.** Using r=257, s=1,028, t=w=1, z=285,407 and k=1 gives N=112,201,829. The two roots modulo N are 2,708,148 and 34,497,369. Their difference has gcd 11,119 with N. Both rational rows 257 and 1,028 have the same prime cofactor larger than 256. Here U=10,091 and V=11,119. The cubic is irreducible over the rationals and its discriminant is coprime to N. This example was generated from the parameters. Four reverse-generated controls all split their corresponding inputs.

**Prescribing the input.** For r=d, s=4d, put h=2d. Choose a line G(x)=lx+c and z=(c²−N)/h². Requiring a second line through the common point to be tangent at t gives exactly the quartic

$$
(k^2+2lk+r+s)^2+8ck-4zk^2-4h^2=0,\qquad t=(k^2+2lk+r+s)/2.
$$

Every rational root was tested, including nonintegral roots. On six fresh semiprimes at each of 20, 32, 48 and 64 bits, 11,424 candidate cubics produced 11,402 admissible quartics and zero rational roots. The other 22 candidates had a discriminant sharing a proper factor with N. All came from the six 20-bit inputs. This finite search used the prescribed slopes, intercepts and d values, and is not a density estimate. In a separate construction that sets U to a small unit and V=N/U, all 1,728 prescribed-input certificates gave valid squares on eligible cubics. All gave trivial gcds, as the identity predicts. [Inputs, certificates and counts](../raw/smoothenum/forced_chords.jsonl)

The discriminant hits have their own mechanism. Modulo a prime divisor of N the cubic is x(x²+Ax+B), where A=l²−r−s−z and B=2cl+rs+(r+s)z. Put j=c/(2d), so z=j² modulo N. Then

$$
\operatorname{disc}f\equiv B^2(A^2-4B)
=B^2\big((l+j)^2-d\big)\big((l-j)^2-9d\big)\pmod N.
$$

At each hidden prime with c and 2d units, at most five slope residues can hit. For a uniformly random slope modulo N this bounds the chance of a nonunit by 5/p+5/q. It places no bound on a method for targeting the exceptional residues. The three low-degree factors reproduced all 22 observed gcds without constructing the cubic. Exhausting slope residues at the hidden primes of the 20-bit controls independently verified the five-residue bound. Those control primes never entered the input-first search.

A further input-first check used the first 256 ordinary Fermat differences M²−N, starting at the next integer above √N. On the twelve inputs where this was a square t², setting r=257, s=1/257, k=1 and z=(1+t)²+2(M−t) gave the same factor via the two chords. The input sizes with hits were six at 20 bits, five at 32 bits and one at 48 bits. This illustrates how a genuine nonsmooth square class can be inserted freely into an already successful dependency. The cost of finding that factor is still paid by the Fermat search. [Independent controls](../raw/smoothenum/mixed_chord_norms.jsonl) · [Lehman on multiplier versions of Fermat search](https://doi.org/10.1090/S0025-5718-1974-0340163-2)

## Closing arbitrarily many binary norms by a rational secant

Let the previous rows be aᵢ²−Nbᵢ² with modular roots aᵢ coprime to N. Multiply aᵢ+bᵢ√N to obtain A+B√N and let R=A²−NB². Thus R is the product of the previous rows and A is their combined root modulo N. Seek one more row Y²−NV²=RW². The known point (A,B,1) gives a rational parametrization of this conic. Intersect it with v(Y−AW)=u(V−BW), with coprime integers u,v. Before primitive normalization the second point is

$$
W_0=u^2-Nv^2,\quad Y_0=-A(u^2+Nv^2)+2NBuv,\quad V_0=B(u^2+Nv^2)-2Auv.
$$

Divide all three coordinates by their common gcd. Then **gcd(Y−AW,N)=gcd(u,N)**. To see this, let p divide N. If p does not divide u, W₀ is a unit there and Y/W is −A modulo p. If p divides u, v is a unit, W₀ has valuation exactly one, and all three raw coordinates are divisible by p. The identity Y₀−AW₀=2u(NBv−Au) is divisible by p². Thus after division W is a unit and Y/W is A modulo p. These arguments also show that the normalizing gcd has gcd(u,N) as its gcd with N. Taking gcd of the roots of the completed batch gives the same divisor since R≡A² modulo N. The proof uses no assumption on the sizes or factorizations of the previous norms.

For a uniform projective direction modulo N, exactly p+q of (p+1)(q+1) classes split N. This follows by choosing the zero-numerator direction at exactly one prime. For balanced factors the probability is of order 1/√N. A deliberately nonuniform direction can do better only by making its numerator share a proper divisor with N. That gcd can be tested before the batch is formed. The five exhaustive small tests covered 2,992 projective classes. On 6,144 additional random closures of batches of one through eight rows, all seven proper factors were also present in the parameter gcd. Uniform projective sampling and the latter random integer directions are separate tests. The classical rational parametrization itself is cheap. The certificate required by a general fast conic solver deserves separate accounting. [Cremona and Rusin on conic parametrization and solution certificates](https://johncremona.github.io/papers/conics.pdf)

## Crossing between different quadratic fields

A common norm from two quadratic fields could supply two individual nonsmooth rows with equal residual R. One explicit way to make them equal is to choose one element in their biquadratic compositum. Put e²=kN, f²=lN, h²=kl with ef=Nh, and take Z=a+be+cf+dh. The two relative norms are A+Be and C+Df, where

$$
\begin{aligned}
A&=a^2+N(kb^2-lc^2)-kld^2,& B&=2(ab-lcd),\\
C&=a^2+N(lc^2-kb^2)-kld^2,& D&=2(ac-kbd).
\end{aligned}
$$

By direct multiplication A²−kNB²=C²−lND²=R. But A−C=2N(kb²−lc²), so both roots are already equal modulo N. For a nonunit R, gcd(a²−kld²,N) detects the same prime support before the fields are used. Across four multiplier pairs and all 24 prescribed inputs, 24,563 unit common norms all had prime factors larger than 256. Every one gave the same modular root. The remaining 13 nonunit cases were all visible in the coefficient gcd. This rules out using the two conjugate projections of this same element for a split. Two independently obtained representations of the same norm are a different problem. The multinorm principle studies products of norm groups and local-global existence, without delivering independent modular roots at a bounded search cost. [Computation](check_mixed_chord_norms.py) · [Pollio and Rapinchuk](https://uva.theopenscholar.com/files/ixqrlw/files/multinorm_reprint_01_9.pdf)

## What would change the exponent assessment?

For an odd semiprime, a fixed unit square class modulo N with a specified representative has two possible modular root classes after identifying each root with its negative. Suppose an independent sampler emits a publicly matched cofactor label d, strips known square multipliers and returns a root of that same representative. Let P(d) be the label probability and t(d) the conditional probability of one of the two root classes. The probability that two independent samples give a *useful* match is exactly

$$
\rho=\sum_d 2P(d)^2t(d)(1-t(d)).
$$

The labels need not be primes. An equality forced between two outputs of a single construction cannot be counted as two independent draws. For m independent samples, the expected number of useful pairs is m(m−1)ρ/2. A search aiming for m=L_N[α,c] with α<1/3 therefore needs that expectation bounded away from zero, plus comparably cheap sampling and indexing. The expectation alone does not guarantee typical success. One surviving target is an independent second representation of a prescribed nonsmooth cofactor with a provable chance of switching root class. The old sealed-root construction gives that chance when its second representation is found without observing the first root's signs. Its known sampling cost remains the obstacle. The random-integer threshold theorem and the present algebraic exclusions cover different models. [Previous sealed-root analysis](../../notes/nfsfruit_results.md) · [Previous short rational relation search](../polylog_factoring_2026_11_27/short-rational-relations.md) · [Balister, Bollobás and Morris](https://annals.math.princeton.edu/2018/188-1/p02)

The [input-dependent coefficient study](adaptive-euler-multipliers.md) follows this test through McKee's full multiplier range. It bounds how often an adaptive coefficient admits a small second multiplier and counts how many primitive multipliers can split a semiprime.

Run with Python, python-flint and gmpy2 from the repository root.

~~~sh
study=experiments/polylog_factoring_2026_11_30
python3 -B "$study/check_forced_chords.py" > /tmp/forced-chords.jsonl
python3 -B "$study/check_mixed_chord_norms.py" /tmp/forced-chords.jsonl > /tmp/mixed-chord-norms.jsonl
python3 -B "$study/check_independent_norms.py" > /tmp/independent-norms.jsonl
python3 -B "$study/verify_independent_norms.py" /tmp/independent-norms.jsonl
~~~
