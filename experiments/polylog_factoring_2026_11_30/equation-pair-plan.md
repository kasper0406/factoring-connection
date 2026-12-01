# Comparing five generators for matching square classes

Freeze this design before running the comparison. Using a new hash seed, generate twelve distinct synthetic balanced Blum semiprimes at each of 40 and 52 bits, stratifying the two factor residues modulo eight. Constructors get only N. Cap each arm at 8,192 generated candidates per input, including duplicates. Keep the sieve expression and the modular square root for every candidate. Fix the multiplier menu in advance to 1, 3, 5, 7, 11, 13, 17, 19.

Compare the following arms.

- Alternate around the square root of N.
- Alternate around square roots of kN, round-robin across the multiplier menu.
- Use successive continued-fraction convergents to the square root of N.
- Interleave the same continued fractions across the multiplier menu.
- At each convergent of the square root of N, try the convergent and the sum and difference with its predecessor.

The main outcome is the first verified proper factor from two distinct nonsquare-class-unit rows with matching signed squarefree part. Exclude absolute squarefree part one, single-square shortcuts and incidental gcds from that outcome and record them separately. Compare candidate counts at matched budgets. For context report the first usable general dependency from all 401-smooth rows on the same stream, using ordinary parity elimination. Distinguish a two-row objective from overall factorization.

Use exact square tests of products after a deterministic local square-class filter. A local match only proposes a pair for exact checking. Canonicalize duplicate pairs of modular root up to sign and signed value before processing them. Report capped counts on all inputs and successes separately, together with successful certificate examples. Do not claim production timings or general factoring complexity from this experiment.
