# Comparing individual norms and pair determinants on the same cubic ideal

For each $n$ use the first eligible auxiliary prime $\ell\le257$, its smallest cubic root, and its least positive exponent $e$ with $\ell^e\ge n^4$, subject to the existing power-search range. Use the inverse class of the lifted root ideal without any torsion translate. Compute one exact least-index ideal $U$ by the earlier algorithm. The three tests below use this same $U$. The first inspects its local valuations at every public root, the second tests all minimizers of the nonzero product of the three determinant readings, and the third scans all positive hull vertices in the three sectors. Each reading goes through a gcd after removing whole powers of $n$. Factors of a test input are used only to make fixtures or verify results. [First-class selection](shanks_auxiliary_powers.py) · [Determinant algorithm](shanks_determinant_flags.py)

The control preserves the exact scale $g$ and modulus $d$ of the planar lattice of $U$. For each input it replaces the cubic root by 256 uniform residues modulo $d$, using Python's Random with seed $41031+n$. Each replacement undergoes the identical vertex search. This matches the lattice index and algorithms. The number of vertices varies with the slope. The earlier 25-class scan used a larger first-vector search budget than the one-class comparison below. [Prior scan and exact minima](shanks-class-minima.md)

| Inputs | Local ideal hits | Minimum-product hits | All-vertex hits | Control minimum hits / runs | Control all-vertex hits / runs | Mean vertices, cubic / control |
|---|---:|---:|---:|---:|---:|---:|
| Prior eight, $35$ to $899$ | 2/8 | 2/8 | 8/8 | 759/2048 | 2048/2048 | 34.8 / 47.4 |
| Prior four, $70747$ to $77837$ | 0/4 | 0/4 | 3/4 | 19/1024 | 900/1024 | 65.8 / 100.6 |
| Prior 31-bit stress input | 0/1 | 0/1 | 0/1 | 1/256 | 10/256 | 117 / 189.7 |
| Fresh six, 26 bits | 0/6 | 0/6 | 1/6 | 1/1536 | 214/1536 | 96.3 / 152.8 |
| Fresh six, 32 bits | 0/6 | 0/6 | 0/6 | 1/1536 | 43/1536 | 118 / 189.2 |

The fresh inputs use $p=\operatorname{nextprime}(2^s+137i)$ and $q=\operatorname{prevprime}(2^{s+1}-193i)$ for $s\in\{12,15\}$ and $1\le i\le6$. The only fresh hit was $34078789=4373\cdot7793$. The unweighted cohort totals supply no evidence of an advantage for cubic orientations. The asymptotic results concern uniform classes and random slopes. Neither experiment establishes the success probability of this particular deterministic selection.

## A divisor visible only in a pair comparison

The scan gives $70747=263\cdot269$, $72899=269\cdot271$, and $75067=271\cdot277$ from the first class. All three previously survived all 25 local ideal tests. Conversely, the earlier class scan split 77837 on its third translate and the new first-class scan misses it.

For $n=70747$ the first auxiliary prime power is $13^{18}$. The computed least-index ideal has index $u=895957797182233838052057375393907$. In $J=uU^{-1}$ the first element $\beta=u$ has all three evaluations equal to $62657\bmod n$. One hull vertex has coefficients
$$
 (a,b)=(1274795048057753954019394108,2549590096115507908038348899).
$$
Lifting it gives a second element $\gamma$ with evaluations $(26344,13223,54649)$ at the public roots in order $1,-2,-1/2$. All four distinct values are units modulo $70747$, so both element norms are units. In the last two columns, the determinant is $62657(54649-13223)$ up to sign, and $\gcd(41426,70747)=269$. Thus the actual pair detects an equality modulo 269 that fails modulo 263. The second element was selected by the planar hull, without a requirement that its own three-dimensional norm be minimal. The `--certificate` option reconstructs the full integer element in the power basis and verifies the raw gcds independently of the normalization.

## Reproducibility

From this directory with Python, SymPy and python-flint installed, run the following.

```sh
python check_shanks_determinant_flags.py
python shanks_determinant_flags.py --certificate 35 77 143 221 323 437 667 899 70747 72899 75067 77837 2144435927
python shanks_determinant_flags.py 33898313 34078789 34330391 34481633 34528477 34565813 2149846243 2153043203 2155139131 2157708871 2160218119 2162868427
```

The checks compare 12,015 complete hulls against independent enumeration, including all slopes of each tested modulus. Every finite edge also satisfies the determinant and length inequalities in the uncompressed count, and each of its checked interior points satisfies the distance-to-endpoint bound. A separate 1025-bit edge exercises compression. Exhaustive enumeration recovers all product minimizers up to sign for 190 small lattices. Direct cubic multiplication and lattice comparison verify the exterior identity for 375 first elements. Enumeration of 660 coefficient cases finds 80 primitive ideal HNFs, including 13 cases with multiple admissible lifts, and verifies the ramified multiplicity bound. The five public-face fixtures check the endpoint and interior gcds and recover a valid quadratic discriminant from the exact interior count. [Executable checks](check_shanks_determinant_flags.py) · [Rarity theorem](shanks-determinant-count.md)
