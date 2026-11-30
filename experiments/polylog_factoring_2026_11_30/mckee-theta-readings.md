# Which class does this input need?

A class-character theta coefficient at the *single index* $N$ records the input-specific class that the [coverage ranking](mckee-quartic-coverage.md) cannot identify. Given a presentation of the class group, a classical decoder recovers that class up to inversion from $O(\log h)$ coefficient readings of absolute error at most $1/16$, where $h$ is the class number. Producing the readings by our working implementation requires an enumeration of the classes. The short query count gives a precision target for a faster evaluator. [Protocol](mckee-theta-protocol.md) · [Reference implementation](mckee_theta_characters.py)

## The four terms at N

Assume $N=pq=a^2+d$ with distinct odd primes $p,q$, $\gcd(a,N)=1$, prime $d\equiv1\bmod8$ of order $N^{2/3}$, and $p,q>B=\lfloor\sqrt{4d/3}\rfloor$. In the ideal class group $G$ of $\mathbb Z[\sqrt{-d}]$, choose $P,Q$ by $(a+\sqrt{-d})=PQ$. The integral ideals of norm $N$ are exactly $PQ,\bar P\bar Q,P\bar Q,\bar P Q$. Their classes, counted with multiplicity, are $1,1,C,C^{-1}$, where $C=[P]^2$. This identity also covers $C^2=1$. For any character $\chi$ of $G$ the coefficient at index $N$ in the ideal-character theta series is therefore
$$
 A_\chi(N)=\sum_{\mathrm NI=N}\chi([I])=2+2\operatorname{Re}\chi(C).
$$
It lies in $[0,4]$. Quadratic characters always give 4 because $C$ is a square. A quartic character of exact order four reads precisely the factor-type sign in the previous study. Higher orders can distinguish classes inside that coset. Hecke's construction gives these weight-one theta series. The Bach–Charles computational reduction concerns even weight and has different hypotheses; it gives no lower bound for these weight-one queries. The project's earlier fixed non-CM coefficient study also concerned a different input. [Hecke theta-series construction, §3.4](https://www.math.mcgill.ca/goren/GS/Thetas.pdf) · [Bach and Charles, §2](https://arxiv.org/pdf/0708.1192) · [Earlier one-coefficient study](../../notes/cuspcoef_results.md)

A *single class* can already be checked cheaply here. For a reduced form $ku^2+2buv+cv^2$ of discriminant $-4d$, complete the square to obtain $(ku+bv)^2+dv^2=kN$. Find both square roots of $kN\bmod d$, try $|ku+bv|\le\sqrt{kN}$ in those progressions, and check the square and the congruence $ku+bv\equiv bv\bmod k$. There are $O(1+\sqrt{kN}/d)=O(1)$ candidate magnitudes at the specified scale since $k\le B$. The finite-field square root can be computed in randomized polynomial bit time. The representation count divided by two gives the number of ideals of norm $N$ in the class, up to the usual inversion convention. For this index inversion leaves the count unchanged. Checking the class $C$ or $C^{-1}$ gives a proper gcd with $N$ from one of the points. If $C=1$, check all the points of the principal class, including the ones different from the planted representation. [McKee, §§2–4](https://doi.org/10.1112/blms/28.4.351)

## Decoding noisy coefficients

Supply invariant factors $G=\prod_i\mathbb Z/m_i$, generator forms, and access to the readings for requested dual coordinates. Let $c(u)=(A_u-2)/2$. Each measured real part then has error at most $1/32$. For each coordinate generator $e_i$, consider $2^j e_i$, for $0\le j\le\lceil\log_2m_i\rceil+1$.

1. Find a common reference $s$ whose measured real part has absolute value at most $3/4$. If some coordinate phase is nonreal, one dyadic multiple has true absolute cosine at most $1/\sqrt2$. Indeed a phase initially within $1/8$ of an integer or half-integer, measured in turns, doubles its nonzero distance from that half-integer grid until it reaches $[1/8,1/4]$. The initial distance is at least $1/(2m_i)$. If no reference is found, all coordinates are real and their measured signs determine them exactly.
2. Use the same reference for every coordinate. For any $u$ use $c(s-u)-c(s+u)=2\sin(\arg\chi_s(C))\sin(\arg\chi_u(C))$. Divide the measured difference by $2\sqrt{1-\widehat c(s)^2}$. This estimates the imaginary part up to the *same* global sign across all coordinates. The denominator before the factor of two is at least $\sqrt7/4$. Perturbing the reference cosine by $1/32$ changes its inferred sine magnitude by less than $0.04$, since the true absolute cosine is at most $25/32$. Thus the imaginary error is less than $0.11$, and the total complex error is less than $1/8$.
3. The measured arguments of the dyadic phases have circular error less than $1/16$ of a turn. Lift the $j$th argument, divided by $2^j$, to the value nearest the previous estimate. Consecutive possible lifts are spaced $2^{-j}$ apart; the true lift is within $3/(16\cdot2^j)$ of that estimate. The error after lifting is below $1/(16\cdot2^j)$. Once $2^j\ge m_i$, rounding after multiplication by $m_i$ recovers the coordinate modulo $m_i$. The slack allows polynomial-bit arithmetic throughout.

This requires $O(\sum_i\log m_i)=O(\log h)$ readings and polynomial decoding work in $\log h$ and the size of the supplied presentation. Ordinary form composition and reduction convert the recovered coordinates to a reduced form. The formula does not supply a fast presentation algorithm for growing $d$. If available characters all have order dividing a fixed $m$, replacing $C$ by $C D^m$ for any class $D$ preserves every reading. The full reduction uses characters of potentially growing order; a single cubic quotient supplies a diagnostic bit. Using powers of two to resolve phase is classical; here the extra measurements at $s\pm u$ recover the missing imaginary parts from real theta coefficients. [Related robust phase estimation](https://arxiv.org/abs/1502.02677)

## What was actually computed

The 36 fresh balanced semiprimes, equally divided across 20, 26 and 32 bits, all supplied a prime label within the fixed 256-position search. No factor-type promise was used. The reference generator computed the partial theta coefficients over the full class group from $N,a,d$, then evaluated the character sum and rounded each requested reading to the nearest $1/8$. All 36 recovered a proper factor. Post-search verification reduced forms attached to the four CRT roots obtained from the factors, checked their multiplicities, and compared the PARI group presentation with exhaustive enumeration of reduced forms. All actual groups in this sample were cyclic. The decoder also passed 7,620 synthetic trials including noncyclic groups, two-torsion, and structured errors of magnitude $1/16$. Those trials verify decoding given readings and do not measure factoring performance. [Raw records](../raw/smoothenum/mckee_theta_characters.jsonl) · [Search and verifier](mckee_theta_characters.py)

| Bits | Inputs | Classes scanned, median | Readings requested, median | Integer square tests for the full table, median | Square tests for the recovered class, median |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 12 | 64 | 17 | 12 | 1 |
| 26 | 12 | 400 | 29 | 37 | 1 |
| 32 | 12 | 1,000 | 32.5 | 136.5 | 1 |

The full-table square-test counts reuse completed squares with the same leading coefficient. They omit the cost of computing the group, reducing forms and testing modular residuosity. Across the sample the decoder asked for 15–35 rounded readings. The full table already contains the answer before decoding. This experiment measures sufficiency and precision, with no end-to-end speed claim.

There is a sharp distinction between querying one class and querying a character sum. In a black-box model with a uniformly hidden $C$ in $H=G^2$, a class query sees the public baseline unless it hits $C$ or $C^{-1}$. For a character of order three nontrivial on $H$, compare equal-prior experiments with $C$ uniform in its kernel in $H$ versus uniform in the complement. Along the all-baseline transcript, $t$ adaptive queries cover at most $2t$ candidates; each conditional population has size at least $|H|/3$. Coupling the transcripts gives distinguishing advantage $O(t/|H|)$. This argument also covers randomized queries by conditioning on their coins. It only limits algorithms using that class-query interface. An algorithm using arithmetic on $N$ can access other information.

## The smallest odd-order test

For $d=233$, the class group of discriminant $-932$ is cyclic of order 12. The irreducible cubic $F(X)=X^3+5X+4$ has discriminant $-932$, which is fundamental. Its splitting field is an unramified cyclic cubic extension of $\mathbb Q(\sqrt{-233})$, corresponding to the unique order-three quotient. For unramified split rational primes, the Frobenius action on the three roots is either the identity (three roots) or a three-cycle (no roots). Since $[Q]=[P]^{-1}$, the types at $p$ and $q$ agree. For a character $\chi$ of order three and the eligible semiprimes of this experiment,
$$
 A_\chi(N)=1+\#\{x\bmod N:F(x)=0\bmod N\}/3.
$$
The answer is 4 for nine roots and 1 for none. The cubic-field/class-group correspondence is classical. This fixed-field diagnostic permits independent evaluation against our theta table. It does not maintain $d\asymp N^{2/3}$ as the inputs grow. [Belabas, Bhargava and Pomerance, §3](https://math.dartmouth.edu/~carlp/PDF/BBPnew21.pdf)

Over a prime field, $\gcd(F,X^p-X)$ identifies the linear factors. We tested the publicly computable replacements $X^{N^j}-X$, $j=1,2,3$, over $\mathbb Z/N$. A failed polynomial division can itself yield a proper integer gcd. For a nonzero root $\alpha$ over the field at $p$, a hit requires its multiplicative order to divide $(pq)^j-1$. Splitting only guarantees that the order divides $p-1$; irreducibility gives a divisor of $p^3-1$. Neither guarantees the requisite condition involving $q$. These operations are related to Frobenius probable-prime tests. [Grantham](https://cr.yp.to/bib/2001/grantham.pdf)

For $0<a\le8000$, $4\mid a$, the prescribed balance screen gave 12 semiprimes, all of the no-root type. The probe found one incidental factor at $j=3$. The disjoint follow-up $8000<a\le80000$ gave 56 semiprimes: 19 with nine roots and 37 with none. All three polynomial gcds were constant for **every one of the 56**. Computing the actual theta coefficient by the full class method gave the correct value on every case. [Diagnostic code](mckee_cubic_reading.py) · [Initial interval](../raw/smoothenum/mckee_cubic_reading.jsonl) · [Disjoint follow-up](../raw/smoothenum/mckee_cubic_reading_extended.jsonl)

## An opposite sign is easy to arrange; applying it locally is the open step

Choose an auxiliary integer $b$ with Jacobi symbol $(b/N)=-1$. Such a $b$ can be sampled from units in two trials on average, and a nonunit may give a factor directly. Put $\eta_p=(b/p)$ and $\eta_q=(b/q)$, so $\eta_q=-\eta_p$. If $z=\chi([P])$, the ordinary multiplicative reading on the planted principal ideal is $zz^{-1}=1$. A reading that applies the local signs *before* multiplying would instead give
$$
 z^{\eta_p}(z^{-1})^{\eta_q}=z^{2\eta_p}.
$$
Its real part is exactly the input-specific real part required above. After the search, the verifier checked this signed product against the actual prime-ideal classes on all 36 inputs. It used the factors only to validate the identity. Any rule that only sees the joint product of $(z,\eta_p)$ and $(z^{-1},\eta_q)$ in the direct product sees $(1,-1)$ for every $z$. In particular, multiplying ordinary abelian character values on these two data cannot implement the requested operation. This obstruction leaves open nonmultiplicative arithmetic constructions.

For example, the quadratic symbol of the conjugate of $\alpha=a+\sqrt{-d}$ modulo $(\alpha)$ reduces to the public Jacobi symbol $(2a/N)$, since $\sqrt{-d}\equiv-a$ there. In the $d=233$, $4\mid a$ diagnostic it equals $(a/d)$ by quadratic reciprocity. In the disjoint follow-up it was positive on 9 of 19 nine-root inputs and 15 of 37 no-root inputs. Both values occur in each type. This was an exploratory check of one symbol. Nonmultiplicative spin symbols have been studied in other fields; their theory supplies no evaluation of the selective character product above in this setting. [Friedlander, Iwaniec, Mazur and Rubin](https://arxiv.org/abs/1110.6331)

Run with PARI/GP on PATH plus Python, python-flint, gmpy2 and SymPy.

~~~sh
study=experiments/polylog_factoring_2026_11_30
python3 -B "$study/mckee_theta_characters.py" > /tmp/mckee-theta.jsonl
python3 -B "$study/mckee_theta_characters.py" --verify /tmp/mckee-theta.jsonl
python3 -B "$study/mckee_cubic_reading.py" > /tmp/mckee-cubic.jsonl
python3 -B "$study/mckee_cubic_reading.py" --extended > /tmp/mckee-cubic-extended.jsonl
python3 -B "$study/mckee_cubic_reading.py" --summary /tmp/mckee-cubic-extended.jsonl
~~~
