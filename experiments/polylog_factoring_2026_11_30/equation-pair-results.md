# Which equations produce useful two-row matches?

The unmultiplied continued-fraction stream was the strongest of five candidate generators for the narrow goal of finding two nontrivial matching square classes. At 52 bits it returned a factor on eleven of twelve inputs within 8,192 candidates, compared with zero for ordinary values near the square root. Conventional multirow elimination on the same continued-fraction stream returned twelve factors and used a median of 863 candidates, compared with 4,229 for the pair search. These are candidate-work measurements on small balanced Blum semiprimes. They establish neither a wall-clock speedup nor a gain over classical CFRAC or NFS. [Design fixed before collection](equation-pair-plan.md) · [Raw outcomes and witnesses](../raw/smoothenum/equation_pair_rules.jsonl)

| Generator | 40-bit pair hits | Median candidates | 52-bit pair hits | Median candidates | 52-bit 401-smooth matrix hits | Median candidates to matrix split |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Ordinary values near √N | 1/12 | beyond cap | 0/12 | beyond cap | 1/12 | beyond cap |
| Near √(kN), eight multipliers | 1/12 | beyond cap | 0/12 | beyond cap | 1/12 | beyond cap |
| Convergents to √N | 12/12 | 555.5 | 11/12 | 4,229 | 12/12 | 863 |
| Convergents, eight multipliers | 12/12 | 999 | 10/12 | 5,555.5 | 12/12 | 2,281.5 |
| Convergents and two adjacent combinations | 12/12 | 1,064.5 | 3/12 | beyond cap | 12/12 | 1,568.5 |

Each median includes all twelve inputs, treating no hit by the common cap as later than every observed hit. We charged duplicates as generated candidates. Gcds found incidentally and single square shortcuts have separate fields in the data. Pair hits exclude both signs of square class one. For example, at 40 bits ordinary near-root values found a direct square that split eleven inputs, despite finding only one useful pair of nonsquare classes. Success on the two-row metric therefore need not translate into an overall factoring win.

## A sign that works before generating a pair

Take a Blum semiprime N and primitive coordinates (u,v) with u coprime to N. Put R = u² − Nv². For any set of rows with a positive square product, assign each row the sign

    s(u,v) = Jacobi(u,N) × (−1 if N = 5 mod 8 and u,v are both odd, otherwise 1).

The product of the signs is negative exactly when the resulting square congruence yields a proper divisor. To see this, an odd prime dividing R cannot divide v by primitivity, and N is a nonzero square modulo that prime. Since N = 1 mod 4, quadratic reciprocity makes its Jacobi symbol modulo N positive. The symbol at 2 is negative precisely for N = 5 mod 8. In that case a primitive row has odd R when the coordinate parities differ, and R = 4 mod 8 when both are odd. Taking the square root of the product thus supplies the indicated sign at 2. The resulting ratio of modular square roots is a root of unity, and for a Blum semiprime its Jacobi symbol is negative exactly when its two CRT signs differ. This extends the preceding v = 1 rule to all primitive binary rows of this form, including convergents and their sums or differences with a predecessor. [Previous public sign](compatible-sieve-relations.md)

For a convergent u/v to √(kN), its residual u² − kNv² equals the signed next complete denominator. This permits maintaining the residual exactly and the numerator modulo 2N by a short integer recurrence. Near √N, the residual instead grows approximately linearly with the distance of the candidate from √N. Collecting small residuals is the classical motivation for CFRAC. The two-neighbor arm uses (u,v) ± the preceding convergent. Unimodularity ensures primitivity. We only claim the pre-sieve sign formula above for k = 1.

## Detecting matches and prior art

Two nonzero integer residuals share their signed squarefree part precisely when their product is a positive square. Our hash consists of the ordinary sign and, at fourteen fixed small odd primes, valuation parity and the Legendre symbol after removing that prime's powers. Equal square classes always give the same hash. Collisions are resolved by exact integer square root and multiplication, followed by a modular gcd. Inputs and generator order were fixed before the comparison. The known prime factors of the synthetic inputs never entered the row generator or factor tests. The two-row detector needs no complete factorization of each residual. The matrix comparator is deliberately simple: it takes only rows completely smooth at 401 and combines their parity vectors. The cap, input family and factor-base bound limit extrapolation. [Reproducer](check_equation_pair_rules.py)

On all 24 single-CF streams combined, retaining every distinct eligible candidate in its hash bucket gave 1,272 candidate pair comparisons up to first success or cap. The public sign would safely skip the 635 same-sign comparisons. The other 637 still need a square check. This counts comparisons and excludes the cost of evaluating Jacobi symbols. Such a small number of exact square checks offers limited scope for saving whole-program time.

Morrison and Brillhart used continued fractions and congruences of squares in the 1970s. Pomerance analyzed the quadratic sieve, and Shanks's SQUFOF developed quadratic-form square detection and multipliers. The project had already recognized its continued-fraction relation family and tested ordinary CFRAC linear algebra. The comparison here concerns the stricter two-row signed-class objective and its prospective sign on binary norm rows. [Morrison and Brillhart](https://doi.org/10.1090/S0025-5718-1975-0371800-5) · [Pomerance](https://math.dartmouth.edu/~carlp/PDF/paper52.pdf) · [Shanks's SQUFOF manuscript](https://homes.cerias.purdue.edu/~ssw/shanks.pdf) · [Project approach W-12](../../APPROACHES.md)

## Verification

Run the generator with Python and gmpy2. The checker also requires python-flint. It checks every returned divisor, every saved two-row certificate, and verifies the candidate count for first success or censoring on twenty input/arm combinations by completely factoring the residuals and tracking their modular square roots. All twenty cases agreed. It also replays the equal-sign pruning counts.

~~~sh
folder=experiments/polylog_factoring_2026_11_30
python3 -B "$folder/check_equation_pair_rules.py" > /tmp/equation-pair-rules.jsonl
python3 -B "$folder/verify_equation_pair_rules.py" /tmp/equation-pair-rules.jsonl
~~~
