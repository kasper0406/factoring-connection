# Which relations go together?

Two tests target different goals. In ordinary NFS the overlap of two spans modulo the old rows gives an exact count of genuinely mixed parity dependencies. On the archived CADO example this predicted 14 independent mixed directions. All 14 passed exact rational and cubic-field square tests and five gave a proper divisor. For the ordinary quadratic sieve and a semiprime with both primes 3 modulo 4, one public sign per candidate, available before sieving, predicts exactly which parity dependencies split the input. Neither test establishes a speedup in collecting smooth relations. [NFS experiment](check_batch_intersection.py) · [Quadratic-sieve experiment](check_qs_split_character.py)

## An exact public sign for the ordinary quadratic sieve

Take an odd nonsquare integer $N\equiv1\pmod4$. Use $Q(x)=x^2-N$ with $\gcd(x,N)=1$, and write $J(u)=(u/N)$ for the Jacobi symbol. Assign the candidate the sign

$$
s_N(x)=J(x)\,(-1)^{\mathbf{1}_{N\equiv5\bmod8}\,\mathbf{1}_{x\text{ odd}}}.
$$

Suppose the selected sieve values multiply to a positive integer square. Put $X=\prod_i x_i$ and $Y=\sqrt{\prod_i Q(x_i)}$. Both are units modulo $N$. Then

$$
\prod_i s_N(x_i)=J(X/Y).
$$

Here the quotient is taken modulo $N$. A negative product always certifies a proper divisor by $\gcd(X-Y,N)$. For $N=pq$ with distinct primes both 3 modulo 4, the converse also holds. Therefore a parity dependency in this class splits if and only if it contains an odd number of negative-tagged rows. The factorization is not needed to compute any tag. Outside this prime class a positive tag product need not predict the gcd.

**Proof.** If an odd prime $\ell$ divides $Q(x_i)$ then $x_i^2\equiv N\pmod\ell$. Since $x_i$ is a unit modulo $N$, $\ell$ does not divide $N$, and $(N/\ell)=1$. Quadratic reciprocity gives $(\ell/N)=(N/\ell)=1$ because $N\equiv1\pmod4$. Every odd prime dividing $Y$ therefore has positive Jacobi symbol. When $N\equiv1\pmod8$, $(2/N)=1$ as well. When $N\equiv5\pmod8$, an odd $x_i$ gives $Q(x_i)\equiv4\pmod8$, contributing two to the exponent of 2 in the product before taking its square root. An even $x_i$ gives an odd sieve value. Since $(2/N)=-1$ in this case, $J(Y)=(-1)^{\#\{i:x_i\ {\rm odd}\}}$. Multiplicativity proves the identity, including for signed sieve values whose product is positive.

Now $z=X/Y$ satisfies $z^2=1\pmod N$ and $J(1)=J(-1)=1$. A negative Jacobi symbol forces $z$ to differ from both global signs. For each odd prime power dividing $N$, a unit square root of $1$ is one of those signs. Hence both gcds with $z\pm1$ are proper. For the stated two-prime class the two mixed local sign patterns have Jacobi symbol $-1$, since $(-1/p)=(-1/q)=-1$. For two primes 1 modulo 4 all four roots have positive Jacobi symbol.

**A selection rule.** If two candidate values have the same signed squarefree part, they form a parity dependency as a pair. In the two-prime class above, opposite tags guarantee that this pair splits $N$ and equal tags guarantee that it gives a trivial gcd. When seeking a partner for one specific such row, all same-tag candidates can be skipped before testing squarefree parts. A general sieve still needs both tags because larger combinations may also use positive-tag rows. More generally, if $A$ is the matrix with one parity row per collected relation and $b_i$ encodes its negative tag, one can solve $A^T c=0$ and $b^T c=1$ directly. Such a vector exists precisely when appending $b$ as a column increases rank. The sign gives no criterion for an individual sieve value to be smooth. The formula is for the unmultiplied polynomial $x^2-N$.

For example, $10^2-77=23$ and $13^2-77=4\cdot23$. The signs are respectively $+1$ and $-1$. Their common squarefree part and opposite signs certify the split before the gcd is evaluated. Indeed $X=130$, $Y=46$ and $\gcd(130-46,77)=7$.

**A barrier for deliberately constructing these pairs.** Given $x^2-du^2=N$, a norm-one Pell unit $a+b\sqrt d$ sends the solution to $(x',u')=(ax+bdu,bx+au)$. If both denominators are units modulo $N$, the modular square root $w=x/u$ of $d$ satisfies $x'=w u'\pmod N$, hence $x'/u'=w$. Within this orbit a matched pair with the original solution gives only a global sign, even with arbitrarily many iterations. Conjugating changes $w$ to $-w$ and also gives only a global sign. A nonunit denominator permits a separate gcd check. For example $24+5\sqrt{23}$ sends $(10,1)$ to $(355,74)$ and keeps $w=10\pmod{77}$. The useful $(13,2)$ has $w=45\pmod{77}$ instead. This narrows the search for a constructive paired family to solutions giving modular roots distinct up to sign. Finding such a pair already suffices to split $N$.

## Checks and limits

We used 48 generated balanced semiprimes of 36 or 44 bits, eight for each pair of prime residue classes $(3,3),(3,7),(7,7),(1,1),(1,5),(5,5)$ modulo 8. We assigned labels to the whole interval of 8,193 candidate integers before any sieve evaluation. The checker takes all unit rows smooth at 401 and checks a kernel basis, every nonempty sum of its first eight members (or the whole basis if smaller), and every pair of matching parity rows. It independently multiplies the signed integer sieve values, takes the exact positive square root and verifies the congruence and gcd. The subsets checked by these three methods overlap. [Per-input results](../raw/smoothenum/qs_split_character.jsonl)

| Prime classes modulo 4 | Inputs | Independent dependency vectors checked | Negative label and split | Positive label and split | Positive label and trivial gcd |
| --- | ---: | ---: | ---: | ---: | ---: |
| Both 3 | 24 | 2,213 | 1,105 | 0 | 1,108 |
| Both 1 | 24 | 2,452 | 0 | 1,253 | 1,199 |

The first group also gave three equal-parity pairs, all correctly predicted to split. That small supply in this window illustrates the difference between recognizing a fruitful pair and generating one cheaply. The tests measure correctness. They did not time a full QS or NFS speedup.

## A rule for two batches in ordinary NFS

Work over $\mathbf F_2$ with the available parity and character columns. Let $H$ be the span of all old rows. Project the new rows in two disjoint batches into the quotient by $H$, and denote their spans there by $U$ and $V$. The number of independent new parity dependencies obtainable only by mixing the batches, modulo all dependencies obtainable from either batch with the old rows, equals

$$
\dim(U\cap V)=\dim U+\dim V-\dim(U+V).
$$

For a proof, consider a dependency involving both batches modulo the old rows. The contributions of its two batches have the same image in the quotient. Conversely, every common image has a representation in both batches, and their difference can be completed by old rows. Mapping a dependency to that common image has kernel exactly the sum of the two individually available dependency spaces, including the old dependencies. This also proves independence of directions constructed from a basis of the intersection. For a single proposed partner on each side the condition is equality of their residual parity vectors. Equal residuals alone do not determine the signs after square roots.

We reused the fixed prefix of 2,050 ordinary and 79 free rows of CADO's public cubic fixture. Assign the 174 reserved rows alternately in their previously fixed hash order to batches of 87. The old matrix has rank 2,129. The batch residual ranks were 16 and 15, with union rank 17. Individually the batches supplied 71 and 72 new parity dependencies. Together they supplied *fourteen more* beyond the sum of those contributions. We constructed a basis for those fourteen mixed directions and checked every square exactly in the cubic field with PARI, squared the root back and checked its modular image. Five basis vectors split the fixture integer. This count depends on the basis. Among all 16,384 combinations of the fourteen verified congruences, exactly 8,192 split. The fixture has two distinct odd prime divisors, so the relative CRT sign is a single bit and multiplication adds that bit modulo two. One nonzero basis bit suffices to make this functional surjective. The checker verifies the count independently by modular multiplication and gcd. The fixture has a repeated prime factor. These were already-collected rows and their full signatures were available. No hidden factor entered the construction of the batches or dependencies. [Data with two complete certificates](../raw/smoothenum/sieve_batch_intersection.json) · [Prior fixture analysis](targeted-dependency-repair.md)

## Relation to prior work and recent proofs

The project already derived a linear sign functional on actual square dependencies, and a formula using higher characters and exact multiplicative coordinates on both NFS sides. The concrete specialization here is that for ordinary QS the character is publicly evaluable from $x$ alone, including the correction at 2. This follows from classical reciprocity and the CRT. Pomerance gives the standard quadratic sieve construction. The distinction between the Jacobi symbols of roots for the two semiprime classes also appears explicitly in the literature. We do not claim priority for the specialization. The quotient-space NFS identity is elementary linear algebra. [Prior project audit, §§3.1–3.5](../../notes/detGRH_codex1_report.md) · [Pomerance](https://math.dartmouth.edu/~carlp/PDF/paper52.pdf) · [Jacobi symbols of square roots](https://eprint.iacr.org/2023/475) · [Buhler, Lenstra and Pomerance on NFS square roots](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1993e/art.pdf)

In the recent Lean argument the terminal theorem concerns nonvanishing of Dirichlet L-functions on a half-plane, and an intermediate result bounds a weighted prime remainder. Choosing a character that distinguishes the outcome of interest is a transferable idea. Neither declaration supplies a pair of simultaneously smooth sieve values with specified residuals and opposite splitting signs. The ordinary NFS algebraic square root introduces information absent from the QS sign formula. Finding a cheap way to predict that information from the input and candidate, or to generate low-cost intersecting batch spans in advance, remains open here. [Lean nonvanishing theorem](https://github.com/lsernau/grh-lean/blob/72fead102f663d5c7a407964a13dc0cf9d977207/grh/src/New/Reduction/OneSidedBound.lean#L239) · [Earlier source inventory](../polylog_factoring_2026_11_29/lean-factoring-inventory.md)

## Reproduce

Use Python with gmpy2 and python-flint, and PARI/GP for the cubic-field certificates. The fixture reader checks the pinned SHA-256. Set the path to gp explicitly if it is outside your PATH.

~~~sh
folder=experiments/polylog_factoring_2026_11_30
python3 -B "$folder/check_qs_split_character.py"
fixture=https://raw.githubusercontent.com/cado-nfs/cado-nfs/692ecb7e62f0f3bdab88ee44cc60b8ded0ea1a1b/tests/sqrt/test-sqrt/c30.purged.gz
curl -fsSL "$fixture" -o /tmp/c30-batch-intersection.purged.gz
PYTHONHASHSEED=0 python3 -B "$folder/check_batch_intersection.py" /tmp/c30-batch-intersection.purged.gz --gp gp
~~~
