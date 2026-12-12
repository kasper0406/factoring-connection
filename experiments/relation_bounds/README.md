# How early can a square dependency appear?

The [research note](relation-bounds.pdf) studies when correlated quadratic-sieve rows can multiply to a square. Read the [LaTeX source](relation-bounds.tex) for the proofs. These are working arguments under review. No result here rules out a fast general factoring algorithm.

## Research questions

| Direction | Starting point | What would improve the result? |
| --- | --- | --- |
| Adaptive sieving | Pages 2–3 bound the supply of dependencies when the candidate list depends on the integer part of $\sqrt N$. | Let a generator choose rows using more information about $N$, with explicit costs or coverage. |
| Exceptional curves | Pages 4–5 classify affine families. The count on all curves assumes the December Vojta preprint. | Resolve nonlinear curves and separate minimal dependencies from trivial products. |
| Tensor cost | Page 6 extends a fixed multiplication cut to simultaneous errors assuming the arithmetic tensor preprint. | Identify which intermediate calculations a constraint evaluator actually has to retain. |

## Research checkpoints · December 12, 2026

These three follow-ups give proposed unconditional arguments in restricted settings. The original geometric and two-error statements on pages 4 and 6 remain conditional. No proof here has had external referee review.

### A. [Choosing sieve lists by adaptive residues](tracks/sieve/README.md)

After learning the integer part of $\sqrt N$, let successive residue queries depend on previous answers. If the combined modulus along each path is at most $X^{\theta+o(1)}$ for fixed $0\le\theta<1/2$, the proposed bound excludes every square dependency on almost all inputs for $c<\sqrt{1-2\theta}/2$. Here $c$ is the constant in $\exp(c\sqrt{\log X\log\log X})$ rows. The new proof uses odd valuations and can strip content forced by the queries.

**Open.** Which dispersed bit masks preserve enough control of the residue counts? Test alternating low bits and account for concentration at powers of two before attempting a uniform bound.

### B. [A minimal five-row conic](tracks/curves/README.md)

The five shifts $0,72,-72,-144,54$ give $\Theta(X^{1/8})$ distinct composite inputs in $[X,2X)$ with a minimal square dependency and proper unit split. At $w=8$ the factors are 1,987 and 8,803. There is no assertion of infinitely many semiprimes. The [sign partition argument](tracks/curves/polynomial-splits.md) explains why the factors are already polynomial in this parameter.

**Open.** Can a closed cycle reach the $X^{1/4}$ scale without substituting a square? Test the quartic for reducibility and the sign assignment before doing a large search. Separately, assess the cost of recognising a family on independently supplied inputs.

### C. [Enforcing multiplication from either end](tracks/tensor/README.md)

For a fixed partition of the operands and any order that appends one prefix or suffix bit at a time, an exact representation of all boundary assignments reaches rank at least $2^{n/9-O(\log n)}$ over any field. A rank-one approximation already defeats the same argument at an early prefix stage under global relative Frobenius error.

**Open.** Does every complete two-ended order still encounter a high approximate rank at a later stage? Find a witness covering a non-negligible part of the table or a full path that avoids one. Scalar evaluation remains outside the model.

### Reproduce the follow-ups

From this directory run `python3 verify.py` with Python 3.10+ and SymPy. The first three scripts can also be run individually with the standard library. The runner compares their output to the recorded results and also checks the symbolic sign partition.

## Reproduce the baseline

Run these commands from this directory with Python 3.10 or later. No third-party Python packages are needed.

```sh
python3 check_relations.py > /tmp/relation-checks.txt
diff -u checks.txt /tmp/relation-checks.txt
```

[Expected output](checks.txt) covers 24,000 input and list combinations, 29 Pell instances and 35 modular line arrangements. These are consistency checks. They do not test asymptotic thresholds. Use `pdflatex relation-bounds.tex` to rebuild the note.

## Prior work in this repository

- [Prime recurrence and singleton removal](../../notes/smoothbuild_results.md) and [the priced valuation model](../../notes/lowerbound_results.md) motivate the first bound.
- [Forced cancellation](../polylog_factoring_2026_11_30/forced-chord-cancellation.md) explains why a square product can still give a trivial gcd.
- [The parity multiplication cut](../polylog_factoring_2026_11_29/parity-multiplication-cut.md) gives the exact identity submatrix used in the approximation argument.
