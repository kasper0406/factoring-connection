# How early can a square dependency appear?

The [research note](relation-bounds.pdf) studies when correlated quadratic-sieve rows can multiply to a square. Read the [LaTeX source](relation-bounds.tex) for the proofs. These are working arguments under review. No result here rules out a fast general factoring algorithm.

## Research questions

| Direction | Starting point | What would improve the result? |
| --- | --- | --- |
| Adaptive sieving | Pages 2–3 bound the supply of dependencies when the candidate list depends on the integer part of $\sqrt N$. | Let a generator choose rows using more information about $N$, with explicit costs or coverage. |
| Exceptional curves | Pages 4–5 classify affine families. The count on all curves assumes the December Vojta preprint. | Resolve nonlinear curves and separate minimal dependencies from trivial products. |
| Tensor cost | Page 6 extends a fixed multiplication cut to simultaneous errors assuming the arithmetic tensor preprint. | Identify which intermediate calculations a constraint evaluator actually has to retain. |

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
