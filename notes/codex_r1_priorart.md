> Source: GPT-6.1-sol (codex exec, web search, high effort), round 1, 2026-10-17. Prompt: codex/r1_priorart.md. Raw: codex/r1_priorart.out. Curated copy; claims not yet independently re-verified by orchestrator unless noted.

# Primary-source prior-art map

**Consulted:** 17 October 2026.  
**Notation:** \(n=\lceil\log_2N\rceil\); \(M(b)\) is the bit cost of multiplying \(b\)-bit integers. Other variables retain each paper’s meaning. Theorem statements below are paraphrases unless explicitly quoted. **VERIFIED** means checked against the source, not an independent verification of its proof. **UNVERIFIED** identifies inaccessible text, unresolved transcription, or missing attribution.

## 1. [AKS] Polynomial characterization and quotient-ring testing

**Source:** Manindra Agrawal, Neeraj Kayal, Nitin Saxena, *PRIMES is in P*. Annals of Mathematics 160 (2004), 781–793; journal PDF consulted. [Primary PDF](https://www.microsoft.com/en-us/research/wp-content/uploads/2016/02/primality_journal.pdf).

- **Problem/input:** Decide primality of a binary integer \(N>1\). Polynomial expressions are evaluated by repeated squaring in explicit finite quotient rings.
- **Statement:** **Lemma 2.1:** for \(a\in\mathbb Z\), \(N\ge2\), and \(\gcd(a,N)=1\),
  \[
  N\text{ prime}\iff (X+a)^N=X^N+a\pmod N.
  \]
  Its composite-case proof explicitly uses the coefficient indexed by a prime divisor.
- **Section 2:** Replace the full polynomial identity by congruences modulo \(X^r-1\). Suitable polynomially bounded \(r\) and sufficiently many shifts \(a\) characterize prime powers; perfect-power detection completes primality testing.
- **Complexity:** The consulted journal algorithm has \(\widetilde O((\log N)^{15/2})\) bit complexity.
- **Primitive/relevance:** Efficient computation and comparison of folded coefficient vectors. Neither Lemma 2.1 nor Section 2 supplies an original support index or a factor from an arbitrary failed polynomial congruence. **VERIFIED.**

## 2. [BGS] Bounded-divisor search by batched products

**Source:** Alin Bostan, Pierrick Gaudry, Éric Schost, *Linear Recurrences with Polynomial Coefficients and Application to Integer Factorization and Cartier–Manin Operator*. SIAM J. Comput. 36(6) (2007), 1777–1806; final author-hosted PDF. [Primary PDF](https://mathexp.eu/bostan/publications/BoGaSc07.pdf).

- **Problem/input:** Binary \(N,b\), \(2\le b<N\); find a prime divisor at most \(b\), or certify its absence.
- **Statement:** **Lemma 13** gives deterministic cost
  \[
  O\!\left(M(\sqrt b\log N)+\log b\,M(\log N)\log\log N\right),
  \]
  with \(O(\sqrt b\log N)\) bits of space.
- **What is computed:** With \(c=\lfloor\sqrt b\rfloor\), compute modulo \(N\)
  \[
  F(i)=\prod_{k=0}^{c-1}(ck+i+1),\qquad 0\le i<c.
  \]
  These transposed blocks cover \(1,\ldots,c^2\); the short remaining tail is handled separately.
- **Hypotheses:** **Theorem 8** requires specified interpolation denominators to be units. Lemmas 12–13 test these conditions; a failed inversion becomes divisor information.
- **Full factorization:** **Theorem 11:** \(O(M(N^{1/4}\log N))\) bit operations.
- **Primitive/relevance:** Direct implementation of the factorial-unit/bounded-divisor predicate, with square-root dependence on the numeric cutoff \(b\). **VERIFIED.**

## 3. [Harvey] Exponent-one-fifth deterministic factoring

**Source:** David Harvey, *An exponent one-fifth algorithm for deterministic integer factorisation*. arXiv:2010.05450v1, 12 October 2020. [Primary PDF](https://arxiv.org/pdf/2010.05450v1).

- **Problem/input:** Complete prime factorization of binary \(N>2\), without supplied factors or group orders.
- **Statement:** **Theorem 1.1:**
  \[
  F(N)=O(N^{1/5}\log^{16/5}N)
  \]
  deterministic classical bit operations.
- **Mechanism:** Search for suitable linear combinations \(aq+bp\), using congruences such as
  \[
  \alpha^{aq+bp}\equiv\alpha^{aN+b}\pmod p,
  \]
  although computations are performed modulo \(N\). Polynomial arithmetic batches collisions modulo hidden prime divisors.
- **Useful subsidiary statements:** **Proposition 2.5** tests for a prime divisor at most \(B\), returning the smallest if present, in \(O(\sqrt B\log^3N)\). **Lemma 2.4** evaluates a degree-\(d\) polynomial on a length-\(m\) geometric progression modulo \(N\) in \(O((d+m)\log^2N)\), under its stated size bounds.
- **Primitive/relevance:** Hidden-prime collision detection and geometric multipoint evaluation over a composite ring. Work remains polynomial in materialized degree/list length, not their logarithms. **VERIFIED.**

## 4. [HH] Log-log improvement

**Source:** David Harvey, Markus Hittmeir, *A log-log speedup for exponent one-fifth deterministic integer factorisation*. arXiv:2105.11105v1, 24 May 2021. [Primary PDF](https://arxiv.org/pdf/2105.11105v1).

- **Problem/input:** Complete factorization of arbitrary binary \(N>2\).
- **Statement:** **Theorem 1.1:** deterministic bit complexity
  \[
  O\!\left(
  \frac{N^{1/5}\log^{16/5}N}{(\log\log N)^{3/5}}
  \right).
  \]
- **Hypotheses:** Unconditional; no known factorization of \(N\). Reduction handles inputs outside the distinct-semiprime core.
- **Mechanism:** Restrict possible factors to residue classes coprime to a product of small primes. Short lattice vectors select useful linear combinations for the giant steps; polynomial arithmetic batches hidden-prime collisions.
- **Complexity variables:** Numeric \(N\), sizes of baby-step/giant-step lists, and explicit polynomial degrees.
- **Primitive/relevance:** A rigorous example of combining public congruence restrictions with batched factor extraction. It does not evaluate exponentially long factorials or prefix predicates in polynomial time in \(n\). **VERIFIED.**

## 5. [Sparse] Sparse interpolation and support reconstruction

**Source:** Joris van der Hoeven, Grégoire Lecerf, *Sparse polynomial interpolation: Faster strategies over finite fields*. Final version, 2 May 2024. [Primary text](https://www.texmacs.org/joris/ffsparse/ffsparse.html), [PDF](https://www.texmacs.org/joris/ffsparse/ffsparse.pdf).

- **Problem/input:** Recover a polynomial from black-box evaluations, with degree bound \(D\), term bound \(T\), evaluation-program length \(L\), over a known finite field \(\mathbb F_q\). Some methods require evaluation over extensions or algebras.
- **Statement:** **Proposition 2:** assuming heuristic \(H_{\rm red}\), \(\log D=O(T)\), and diversification, a Monte Carlo algorithm recovers at least \((1-\eta)t\) terms in
  \[
  O^\flat(LT\log D\log q).
  \]
  \(H_{\rm red}\) assumes suitable uniformity and independence of exponent reductions.
- **Other interfaces:** **Algorithm 4** uses \(2T\) geometric evaluations, root finding, and discrete logarithms. Suitable root-of-unity orders must distinguish exponents.
- **Characteristic restriction:** Section 3.2’s derivative-ratio recovery requires characteristic zero or characteristic exceeding every individual degree; it divides \(e_ic\) by \(c\).
- **Primitive/relevance:** Recover isolated terms from cyclic projections under sparsity and field assumptions. The brief’s \(F_N\) has exponentially large support on balanced semiprimes; neither ordinary sparsity nor the derivative-ratio interface transfers. **VERIFIED.**

## 6. [Tal] Modular factorials below the square-root barrier

**Source:** Yann Tal, *Computing Modular Factorials Below the Square-Root Barrier*. ECCC TR26-211; submitted 25 September, published 26 September 2026; 69-page September PDF. [Record](https://eccc.weizmann.ac.il/report/2026/211/), [primary PDF](https://eccc.weizmann.ac.il/report/2026/211/download).

- **Input/problem:** Known prime \(p\), binary cutoff \(t\), supplied divisor \(q\), and prime-power modulus \(p^k\).
- **Statements:** **Theorems 1.1–1.2**, \(q\mid p-1\): compute \(t!\bmod p\) or \(p^2\) in \(\widetilde O(q^c+\sqrt{p/q})\). **Theorem 1.3**, fixed odd prime-power \(r\), \(q\mid\Phi_r(p)\), supplied \(\mathbb F_{p^r}\) and compatible character:
  \[
  \widetilde O_r\!\left(k^{O_r(1)}
  \left[q^{c_r}+(\Phi_r(p)/q)^{1/(2\varphi(r))}\right]\right).
  \]
  Field/character construction makes the corresponding bound Las Vegas expected.
- **Identity audit:** Equation (2),
  \[
  (aK)!\equiv(-1)^{a-1}\rho_{\mathfrak p}(J_a(\chi))(K!)^a,\quad K=(p-1)/q,
  \]
  requires compatible order-\(q\) characters and reduction above known \(p\). **Theorem 1.5** reconstructs Jacobi sums from known prime-ideal data. **Propositions 5.1, 7.1** use base-\(p\) digits, normalized Gauss sums, and \(p\)-adic gamma identities. Wilson complementation also requires prime \(p\).
- **Primitive/relevance:** Known-prime factorial ratios; elementary interval-product identities survive over rings, but these character and local-reduction procedures do not give an unknown-factor-modulus routine. **VERIFIED statements; transferred algorithm UNVERIFIED.**

## 7. [Coppersmith] Exactly which known bits suffice

**Source:** Don Coppersmith, *Small Solutions to Polynomial Equations, and Low Exponent RSA Vulnerabilities*. Journal of Cryptology 10 (1997), 233–260; journal PDF, Sections 10–11. [Primary PDF](https://link.springer.com/content/pdf/10.1007/s001459900030.pdf).

- **Problem/input:** Binary \(N=PQ\), with contiguous leading bits of one factor supplied.
- **Statement:** **Theorem 4:** polynomial-time factorization given the high-order \(\frac14\log_2N\) bits of \(P\). For balanced factors, this is approximately half of \(P\)’s bits. **Theorem 5** gives the corresponding low-order-bit result.
- **Construction/hypotheses:** Use the irreducible integer polynomial
  \[
  f(x,y)=(P_0+x)(Q_0+y)-N.
  \]
  **Theorem 2** requires individual degrees at most \(\delta\), scaled coefficient height \(W\), and
  \[
  XY<W^{2/(3\delta)-\epsilon}2^{-14\delta/3}.
  \]
  **Corollary 2** reaches \(XY\le W^{2/(3\delta)}\) using additional guessing.
- **Dimension/cost:** Reduced lattice dimension \(2k\delta+\delta^2\), \(k=O(1/\epsilon)\). At the boundary, \(\epsilon=1/\log W\); here \(\delta=1\), giving \(O(\log N)\) dimension and polynomial bit cost. A single explicit polynomial exponent for that cost is **not stated**.
- **Primitive/relevance:** Decode a sufficiently accurate contiguous-bit approximation; arbitrary correlated bits are not this interface. **VERIFIED.**

## 8. [Regev] Noisy dual samples and classical decoding

**Source:** Oded Regev, *An Efficient Quantum Factoring Algorithm*. arXiv:2308.06572v3, 7 January 2024. [Primary text](https://arxiv.org/html/2308.06572v3).

- **Problem/input:** Binary \(N\); small coprime \(b_i\), squared generators \(a_i=b_i^2\), and
  \[
  \mathcal L=\{z:\prod_i a_i^{z_i}=1\bmod N\}.
  \]
- **Statement:** **Theorem 1.1** provides factoring using \(d+4\) quantum runs and polynomial classical processing, conditional on a sufficiently short \(u\in\mathcal L\setminus\mathcal L_0\), where \(\mathcal L_0\) corresponds to \(\prod b_i^{u_i}=\pm1\).
- **Consumed samples:** **Lemma 4.4:** \(m\ge d+4\) independent uniform dual cosets \(v_i\), observed as \(w_i\) with torus Euclidean error below \(\delta\).
- **Exact separation:** Set \(S=\delta^{-1}\). Lifted vectors shorter than
  \[
  \delta^{-1}(4\det\mathcal L)^{-1/m}/6
  \]
  project into \(\mathcal L\), with probability at least \(1/4\).
- **Parameters/precision:** \(d\approx\sqrt n\), \(R=\exp(C\sqrt n)\), \(\delta=\sqrt d/(\sqrt2R)\); dyadic denominator \(D=\Theta(\sqrt dR)\). Thus coordinates need \(O(\sqrt n+\log n)\) bits.
- **Primitive/relevance:** Decode supplied informative samples. No classical sampler is furnished. **VERIFIED.**

## 9. [Pilatte] Unconditional short-basis existence for modified generators

**Source:** Cédric Pilatte, *Unconditional correctness of recent quantum algorithms for factoring and computing discrete logarithms*. arXiv:2404.16450v3, 24 August 2026. [Primary text](https://arxiv.org/html/2404.16450v3).

- **Problem/input:** Binary \(N\), independently sampled prime generators \(b_i\le X\), excluding divisors of \(N\); optional arbitrary unit generators \(x_j\).
- **Statement:** **Theorem 3.18:** with
  \[
  d=\lceil\sqrt{\log N}\rceil,\qquad X=d^{1000d},
  \]
  the relation lattice in dimension \(d+r\) has a basis of norm
  \[
  \ll e^{42(d+r)}
  \]
  with probability \(1-O(d^{-d})\).
- **Algorithmic theorem:** **Theorem 1.1:** constant-success factoring with \(O(\sqrt n)\) quantum calls, \(O(n^{3/2}\log^3n)\) gates per circuit, and randomized polynomial classical work.
- **Postprocessing interface:** Uses the Ekerå–Gärtner decoder below: \(O(d)\) sufficiently accurate independent dual samples, exponentially small error in \(d\), hence \(O(d)\)-scale coordinate precision. Factoring uses a relation lattice augmented by a random unit whose order is recovered.
- **Primitive/relevance:** Removes a structural conjecture for the modified generator distribution. It proves existence of a short basis and correctness of quantum acquisition plus decoding; it does not construct that basis classically from \(N\). **VERIFIED.**

## 10. [EG] A separately stated classical recovery lemma

**Source:** Martin Ekerå, Joel Gärtner, *Extending Regev’s factoring algorithm to compute discrete logarithms*. arXiv:2311.05545v2, 30 January 2024. [Primary text](https://arxiv.org/html/2311.05545v2).

- **Problem/input:** Explicit approximate dual-coset samples for an unknown integer lattice \(\mathcal L\subseteq\mathbb Z^d\).
- **Statement:** **Lemma 2:** let \(d+4\le m=O(d)\), \(\det\mathcal L<2^{d^2}\), and \(T=\exp(O(d))\). Given approximations \(w_i\) to independent uniform dual cosets with sufficiently small error \(\delta=\exp(-O(d))\), an efficient classical algorithm recovers a sublattice containing every vector of \(\mathcal L\) of norm at most \(T\), with probability at least \(1/4\).
- **Quantitative requirement:** Its proof requires
  \[
  2^{(d+m)/2}\sqrt{d+m}\sqrt{m+1}\,T
  <\delta^{-1}(4\det\mathcal L)^{-1/m}/6.
  \]
- **Precision/noise:** Error bounds apply to every consumed sample; this lemma does not license arbitrary outliers. Rounding each coordinate sufficiently finely requires \(O(d+\log d)\) bits for these parameters.
- **Primitive/relevance:** Basis recovery when short vectors generate the full lattice; otherwise only the stated sublattice guarantee. The decoder consumes samples, not merely a short-relation existence assertion. **VERIFIED.**

## 11. [Gao] Rank-three lattices and the second vector

**Source:** Yiming Gao, Yansong Feng, Honggang Hu, Yanbin Pan, *On Factoring and Power Divisor Problems via Rank-3 Lattices and the Second Vector*. arXiv:2512.19076v1, 22 December 2025. [Primary text](https://arxiv.org/html/2512.19076v1).

- **Problem/input:** Binary balanced semiprime \(N=pq\), with \(p,q=\Theta(N^{1/2})\); algorithmically chosen moduli and candidate residues.
- **Statement:** **Theorem 1.1** claims deterministic cost
  \[
  O\!\left(N^{1/5}\log^{13/5}N/(\log\log N)^{3/5}\right).
  \]
- **Concrete construction:** For a candidate \(p\equiv j\bmod m\), use \(f(x)=x+jm^{-1}\bmod N\), and the rank-three lattice generated by coefficient vectors of
  \[
  N,\quad f(xX),\quad f(xX)^2.
  \]
- **Hypotheses:** **Lemma 4.4** specifies \(j\in\mathbb Z_m^\times\), invertible \(m\bmod N\), \(X=\lfloor N^\beta/m\rfloor\), \(1/3\le\beta\le1/2\), and \(72<m<N^{(1-\beta)/2}/2\). It identifies the trivial shortest vector and asserts a nonzero quadratic coordinate in the second LLL vector.
- **Primitive/relevance:** Construct a useful quadratic congruence while avoiding a predetermined uninformative linear relation. Candidate-residue enumeration remains charged.
- **Status:** **VERIFIED as preprint statements; proof and implementation not independently reproduced.**

## 12. [Cleve] Oracle order-finding lower bounds

**Source:** Richard Cleve, *The query complexity of order-finding*. arXiv:quant-ph/9911124v1, 30 November 1999. [Primary PDF](https://arxiv.org/pdf/quant-ph/9911124v1).

- **Problem/input:** Unknown permutation \(\pi\) of \(2^a\) labels, supplied \(y_0\), access only through queries returning \(\pi^x(y)\), with \(0\le x<2^b\).
- **Statements:** For \(b\ge a\), **Theorem 1** requires
  \[
  \Omega\!\left(\sqrt{2^a/b}\right)
  \]
  deterministic queries. **Theorem 2** requires
  \[
  \Omega(2^{a/3}/\sqrt b)
  \]
  randomized queries for success probability bounded away from zero.
- **Complexity variables:** Label length \(a\), exponent length \(b\), and oracle queries; arbitrary local computation is outside this resource measure.
- **Primitive/relevance:** A lower bound for a precisely restricted information-access model. It does not establish a classical lower bound for explicit modular integers, whose arithmetic representation can be exploited. **VERIFIED.**

## 13. Lipton 1994: many rational roots versus factoring

**Source:** Richard J. Lipton, *Straight-line complexity and integer factorization*. ANTS I, LNCS 877 (1994), 71–79. [Publisher record](https://link.springer.com/chapter/10.1007/3-540-58691-1_45), [primary two-page preview](https://page-one.springer.com/pdf/preview/10.1007/3-540-58691-1_45).

- **Problem/input:** Relate short arithmetic descriptions of polynomials with many distinct rational roots to the cryptographic hardness of factoring.
- **Verified introductory statement:** If, for every \(m\), some polynomial
  \[
  (X-a_1)\cdots(X-a_m)g(X)
  \]
  with distinct rational \(a_i\) has sufficiently short polylogarithmic straight-line complexity, factoring cannot have the asserted cryptographic hardness.
- **Representation/hypotheses:** Section 2 starts computations from \(1\) and variables and permits rational-function intermediates. Arbitrary integer constants are explicitly discussed as a conjectural extension.
- **UNVERIFIED:** Full numbered theorem, precise root-height bounds, success distribution, quantitative circuit-size tradeoff, and exact allowed operation set: the available preview ends before the theorem.
- **Primitive/relevance:** Direct prior formulation of the connection between compressed products/many roots and factoring. Do not attribute a precise factorial theorem to this paper without the missing pages.

## 14. Lipton 2009: the factorial-GCD binary search

**Source:** Richard J. Lipton, *Factoring and Factorials*, 23 February 2009; author exposition. [Primary author article](https://rjlipton.com/2009/02/23/factoring-and-factorials/).

- **Problem/input:** Factor binary \(N\), given efficient straight-line factorial computations.
- **Statement:** **Theorem 1** asserts that \(O(\log^c t)\)-length straight-line computations for \(t!\) imply polynomial-size factoring circuits; the article separately identifies uniformity as necessary for a uniform conclusion.
- **Operational reduction:** Evaluate \(t!\bmod N\), compute \(\gcd(t!,N)\), and binary-search cutoffs. A proper GCD ends the search; otherwise the GCD is \(1\) or \(N\), determining the next interval.
- **Complexity:** \(O(\log N)\) factorial queries; each supplied division-free program can be evaluated modulo \(N\), avoiding enormous integer intermediates.
- **Primitive/relevance:** This is a close prior formulation of the brief’s prefix/factorial-unit strategy.
- **Qualification:** For the project, require a uniformly available factorial evaluator or explicitly bounded advice. Mere existence of unrelated short programs should not be silently promoted into an implementable uniform oracle. **VERIFIED author statement and reduction.**

## 15. Shub–Smale: factorial multiples and the \(\tau\)-conjecture

**Source:** Michael Shub, Steve Smale, *On the intractability of Hilbert’s Nullstellensatz and an algebraic version of “NP ≠ P?”*. Duke Math. J. 81 (1995), 47–54; readable manuscript dated 21 June 1994. [Author-hosted paper](https://profshub.github.io/articles/1995-Intractability_of_Hilberts_Nullstellensatz.pdf), [readable manuscript copy](https://janos.cs.technion.ac.il/COURSES/238900-13/Papers-1/ShubSmale-pap97.pdf).

- **Problem/representation:** Constant-free straight-line computation from \(1\), using \(+,-,\times\); arithmetic-operation complexity.
- **Statement:** The unnumbered **Main Theorem:** if factorials are not ultimately easy—there is no sequence of nonzero multiples \(m_t t!\) with polylogarithmic straight-line complexity—then Hilbert’s Nullstellensatz is intractable and \(P_{\mathbb C}\ne NP_{\mathbb C}\).
- **Intermediate theorem:** **Theorem 2:** a polylogarithmic BSS algorithm deciding whether \(z\in\{1,\ldots,t\}\) would make \(t!\) ultimately easy.
- **Conjecture:** The standard \(\tau\)-conjecture bounds the number of distinct integer roots of nonzero \(f\in\mathbb Z[X]\) by \((1+\tau(f))^C\).
- **Primitive/relevance:** Conditional complexity connections, not an evaluator. Exact factorials, arbitrary multiples, uniform algorithms, and arithmetic-operation bounds are different interfaces. **VERIFIED; standard conjecture formulation also checked in Bürgisser below.**

## 16. Bürgisser: factorial complexity versus permanent complexity

**Source:** Peter Bürgisser, *On Defining Integers And Proving Arithmetic Circuit Lower Bounds*. Computational Complexity 18 (2009), 81–103; author-uploaded manuscript. [Primary author upload](https://www.researchgate.net/publication/226946788_On_Defining_Integers_And_Proving_Arithmetic_Circuit_Lower_Bounds), [publisher record](https://link.springer.com/article/10.1007/s00037-009-0260-x).

- **Problem/representation:** Complexity of integer sequences and univariate polynomial families, measured by constant-free division-free circuit size \(\tau\), or rational circuit complexity allowing divisions.
- **Statement:** **Main Theorem 1.2:** hardness of factorials, truth of the \(\tau\)-conjecture, and the specified Taylor-approximation hardness statements each imply that the permanent lacks polynomial-size constant-free division-free circuits.
- **Equivalent useful direction:** Polynomial \(\tau(\mathrm{Per}_m)\) implies \(\tau(t!)=(\log t)^{O(1)}\); corresponding compressed Pochhammer and Taylor families follow through the paper’s general theorem.
- **Hypothesis audit:** The paper expressly warns that its permanent condition is not known equivalent to ordinary \(VP\ne VNP\). **Corollary 4.2** uses GRH for an implication involving arbitrary complex constants.
- **Primitive/relevance:** A precise conditional barrier to proving factorial or truncation hardness. It supplies no unconditional factoring algorithm or composite-ring prefix test. **VERIFIED.**

## 17. Cheng: short programs for multiples of factorials

**Source:** Qi Cheng, *On the Ultimate Complexity of Factorials*. Theoretical Computer Science 326 (2004), 419–429; 12-page author manuscript, internally undated. [Primary PDF](https://qcheng2023.github.io/paper/factorial.pdf).

- **Problem/input:** Given binary \(t\), construct a short constant-free division-free straight-line program for a nonzero multiple of \(t!\).
- **Statement:** **Theorem 1**, assuming **Conjecture 1** on smooth-number density in Hasse-length intervals: there are constants \(c_1,c_2\) such that program length is at most
  \[
  L_t[c_1]=\exp(c_1\sqrt{\log t\log\log t}),
  \]
  and randomized construction takes \(L_t[c_2]\) time.
- **Mechanism/hypotheses:** Elliptic-curve division polynomials compactly produce integers divisible by many primes; the smoothness conjecture controls coverage.
- **Complexity variables:** Numeric factorial index \(t\), program length, and actual construction time.
- **Primitive/relevance:** A compressed divisibility-cover integer. It is an arbitrary multiple, potentially introducing extra prime divisors and valuations. Consequently, taking its GCD with \(N\) does not implement the exact predicate \(\gcd(N,t!)=1\). **VERIFIED conditional statement; manuscript revision date UNVERIFIED.**

## 18. Cheng: the related paper is about torsion, not a new factorizer

**Source:** Qi Cheng, *Straight Line Programs and Torsion Points on Elliptic Curves*. Computational Complexity 12 (2003), 150–161; author manuscript. Preliminary version: *Some Remarks on the L-Conjecture*, ISAAC 2002. [Primary PDF](https://qcheng2023.github.io/paper/BSS.pdf), [author publication list](https://qcheng2023.github.io/pub.html).

- **Problem/representation:** Bound rational roots and low-degree irreducible factors of small arithmetic circuits over a fixed number field \(k\).
- **Hypothesis:** **Conjecture 2**, the WL-conjecture, posits
  \[
  N_{d,k}(f)\le c_1\,2^{c_2L(f)}d^{c_3},
  \qquad c_2<1/72.
  \]
- **Statement:** **Theorem 1:** under WL, torsion over an extension \(K/k\) of degree \(D\) is bounded by \(c_4D^{c_5}\), with constants depending only on \(k\).
- **Concrete ingredient:** Division polynomial \(P_m\) has a straight-line program of length at most \(72\log m+60\); rational torsion produces many roots.
- **Primitive/relevance:** Explains why elliptic-curve constructions of many-root polynomials interact with root-count conjectures. No factorial-unit or support-index algorithm follows.
- **Status:** **VERIFIED; author manuscript’s revision date UNVERIFIED.**

## 19. Allender–Bürgisser–Kjeldgaard-Pedersen–Miltersen: succinct numeric properties

**Source:** Eric Allender, Peter Bürgisser, Johan Kjeldgaard-Pedersen, Peter Bro Miltersen, *On the Complexity of Numerical Analysis*. SIAM J. Comput. 38(5) (2009), 1987–2006; author-hosted prepublication manuscript. [Primary PDF](https://www3.math.tu-berlin.de/algebra/work/submitted.july.pdf).

- **Problem/input:** Division-free integer SLP, plus a binary degree threshold or bit index; determine degree, sign, equality, or a bit of its represented integer.
- **Statements:** **Proposition 2.3:** \(\mathrm{DegSLP}\) polynomial-time many-one reduces to \(\mathrm{PosSLP}\). **Proposition 2.4:** \(\mathrm{BitSLP}\) is hard for \(\#P\). Section 4 places these problems in the counting hierarchy.
- **Representation/hypotheses:** Integer arithmetic circuits can encode exponentially long integers and exponentially large polynomial degrees.
- **Complexity variables:** Circuit description size and binary query length—not expanded integer length or polynomial degree.
- **Primitive/relevance:** Formalizes why reading a degree, sign, or digit from a compact arithmetic description can be a substantial operation. This is not a hardness theorem specifically for \(F_N\), and its ordered-integer reductions do not automatically apply over \(\mathbb Z/N\mathbb Z\).
- **Status:** **VERIFIED in the consulted manuscript; exact manuscript date UNVERIFIED.**

## 20. Koiran–Perifel: coefficient-zero and degree problems

**Source:** Pascal Koiran, Sylvain Perifel, *The Complexity of two Problems on Arithmetic Circuits*. Manuscript dated 24 August 2007; HAL deposit ensl-00167613v1, 21 August 2007; TCS 389 (2007), 172–181. [Author publication page](https://sites.google.com/view/pascal-koiran/publications), [HAL destination](https://prunel.ccsd.cnrs.fr/ensl-00167613).

- **Problem/input:** Arithmetic circuit and a specified monomial, or a binary degree threshold.
- **Results:** Coefficient-zero testing is \(P^{\#P}\)-hard under strong nondeterministic Turing reductions, even with polynomially bounded formal degree. Over a field of positive characteristic \(p\), the coefficient-zero problem is classified using \(\mathrm{Mod}_pP\); degree testing has a \(\mathrm{coNP}^{\mathrm{Mod}_pP}\) upper bound.
- **Representation/hypotheses:** Field arithmetic circuits with constants restricted in the stated model; characteristic is a field characteristic.
- **Primitive/relevance:** Complexity classification of specified-coefficient queries. These are general-circuit results, not lower bounds for the particular binomial family or for unknown composite characteristic.
- **Status:** Bibliography and indexed primary manuscript text checked. HAL full-text access was blocked; **exact numbered positive-characteristic theorem and full reduction conditions UNVERIFIED**. The accessible FMM results below provide cleaner verified coefficient-zero statements.

## 21. Fournier–Malod–Mengel: cleaner coefficient-zero classifications

**Source:** Hervé Fournier, Guillaume Malod, Stefan Mengel, *Monomials in arithmetic circuits: Complete problems in the counting hierarchy*. Author manuscript dated 11 April 2012; STACS 2012. [Primary PDF](https://www3.math.tu-berlin.de/algebra/work/monomialsSTACS12.pdf).

- **Problem/input:** Integer arithmetic circuit \(C\) and explicitly encoded monomial \(m\); decide whether \([m]C=0\).
- **Statements:** **Theorem 3.1:** ZMC is \(C_{=}P\)-complete for multiplicatively disjoint circuits and formulas. **Theorem 3.2:** unrestricted ZMC belongs to \(\mathrm{coRP}^{PP}\). **Theorem 3.3:** ZMC is coNP-complete for monotone formulas and monotone circuits.
- **Hypotheses:** Exact integer coefficients; monotonicity excludes cancellation but not combinatorial coefficient difficulty.
- **Complexity variables:** Circuit size, variables, and exponent encodings. Formula restrictions and unrestricted shared circuits have different classifications.
- **Primitive/relevance:** Strong evidence against treating generic coefficient access as a routine compressed-polynomial operation. Finding any support index of a nonzero polynomial is a different task: the theorems do not directly classify that search problem for \(F_N\). **VERIFIED.**

## 22. Kayal–Saha: degree testing and restricted valuation bounds

**Source:** Neeraj Kayal, Chandan Saha, *On the Sum of Square Roots of Polynomials and Related Problems*. ECCC TR10-189, 2010; 15-page report consulted. [Record](https://eccc.weizmann.ac.il/report/2010/189/), [primary PDF](https://eccc.weizmann.ac.il/report/2010/189/download/).

- **Problem/input:** Arithmetic circuit plus binary degree threshold; separately, explicitly bounded-degree radical expressions.
- **Statements:** **Theorem 1.5 / Theorem 4.5:** \(\mathrm{DegSLP}\in\mathrm{coRP}^{PP}\).
- **Valuation theorem:** **Theorem 2.1:** over a characteristic-zero field, for
  \[
  S=\sum_{i=1}^{m}c_i g_i(X)\sqrt{f_i(X)},
  \quad \deg f_i,\deg g_i\le d,\quad f_i(0)\ne0,
  \]
  either \(S=0\), or its first nonzero power-series exponent is at most \(dm^2+m\).
- **Hypotheses:** Characteristic zero; formal power-series square roots in an appropriate extension. The argument uses Wronskians and ordinary derivatives.
- **Complexity variables:** Number of summands \(m\), explicit degree bound \(d\), or circuit/query size for DegSLP.
- **Primitive/relevance:** A bounded-prefix certificate for a restricted expression class. It does not extend to arbitrary exponential-degree SLPs or to \(R_N\), where the brief’s ordinary derivatives vanish. **VERIFIED.**

## 23. Perrucci–Sabia: real-root hardness is a different problem

**Source:** Daniel Perrucci, Juan Sabia, *Real roots of univariate polynomials and straight line programs*. Journal of Discrete Algorithms 5 (2007), 471–478; journal PDF. [Primary institutional PDF](https://bibliotecadigital.exactas.uba.ar/download/paper/paper_15708667_v5_n3_p471_Perrucci.pdf).

- **Problem/input:** Univariate integer polynomial represented by a straight-line program using \(1,-1,X\) and \(+,-,\times\).
- **Statement:** **Theorem 7:** deciding whether the polynomial has a real root is NP-hard. The construction also places possible roots in \((-1,1)\); later results concern approximation.
- **Hypotheses:** Ordered characteristic-zero setting. Chebyshev polynomials encode Boolean assignments.
- **Complexity variables:** SLP length and binary rational endpoint descriptions.
- **Primitive/relevance:** An obstruction to generic real-root extraction from compact circuits. It is not a theorem that deciding whether the fixed point \(0\) is a root is hard: that is ordinary evaluation. Nor is it a composite-modulus valuation theorem. **VERIFIED.**

## 24. Dutta–Jindal–Pandey–Sinhababu: truncation is already close prior art

**Source:** Pranjal Dutta, Gorav Jindal, Anurag Pandey, Amit Sinhababu, *Arithmetic Circuit Complexity of Division and Truncation*. CCC 2021, Article 25. [Primary proceedings PDF](https://drops.dagstuhl.de/storage/00lipics/lipics-vol200-ccc2021/LIPIcs.CCC.2021.25/LIPIcs.CCC.2021.25.pdf).

- **Problem/input:** Compressed rational/algebraic series; circuit size of their degree-\(d\) truncations.
- **Statements:** **Theorem 6 / 26:** if \(\deg g\le d\), \(\deg h=d_h\), \(g\) has circuit size \(s\), and \(g/h\in\mathbb F[[X]]\), its truncation has circuit size \(\mathrm{poly}(s,d_h,\log d)\).
- **Conditional hardness:** **Theorem 30:** polylogarithmic constant-free circuits for both indicated adjacent truncations of \((1+X)^{-d-1}\) imply \(\tau(t!)=O(\log^{c+1}t)\). **Theorem 32:** small truncations of all \((1+k^2X)^{i/k}\), \(1\le i<k\), imply nonuniform polynomial-time factoring.
- **Hypotheses:** Field setting; constant-free restrictions matter. The low-denominator-degree proof uses factorization over an algebraic closure and derivative identities.
- **Complexity variables:** Denominator degree \(d_h\), not merely its circuit size; distinction between circuit existence and uniform construction.
- **Primitive/relevance:** Particularly close to the proposed compact-prefix operation. No composite-ring extension or efficient general truncation construction is established. **VERIFIED.**

## 25. Power of a sparse polynomial: a precise hardness reduction

**Published attribution:** A matching primary theorem specifically phrased this way was **UNVERIFIED** in this search. The following is a direct reduction, not an attributed novelty claim.

- **Problem/input:** Sparse \(f\in\mathbb Z[X]\), positive integer \(m\), binary target exponent \(K\); decide whether \([X^K]f^m=0\).
- **Derived statement:** Nonzeroness is NP-hard even for unit coefficients.
- **Proof/interface:** For Exact-3-Cover on \(3m\) elements, set \(B=m+1\) and
  \[
  f(X)=\sum_{S}X^{\sum_{j\in S}B^j},
  \qquad K=\sum_{j=1}^{3m}B^j.
  \]
  Choosing \(m\) terms creates no base-\(B\) carries. Thus \([X^K]f^m\) is \(m!\) times the number of exact covers.
- **Representation/cost:** Sparse input and all exponents have polynomial binary length; the power has a compact repeated-squaring circuit.
- **Hypotheses:** Exact characteristic-zero nonnegative coefficients.
- **Composite-ring qualification:** Modulo \(N\), a positive count can disappear, including through \(m!\). Therefore this reduction does not automatically prove the corresponding composite-modulus hardness.
- **Relevance:** Short powering descriptions do not make specified-coefficient extraction generically easy.

## 26. First surviving binomial index: explicit prior formulation

**Source:** OEIS A020639, *Least prime factor of n*; sequence author David W. Wilson; relevant contribution and proof by Stanislav Sykora, 29 July 2017. Current entry consulted. [Primary attributed contribution](https://oeis.org/A020639).

- **Problem/input:** Integer \(N>1\); characterize its smallest prime divisor.
- **Statement:** The contribution identifies it as the smallest \(k\), \(1<k\le N\), for which \(N\nmid\binom Nk\).
- **Proof content:** It explicitly uses
  \[
  k\binom Nk=N\binom{N-1}{k-1}
  \]
  for coprime indices, and a prime-adic valuation argument at a prime divisor.
- **Hypotheses:** All integers \(N>1\), including prime powers. For prime \(N\), the permitted endpoint \(k=N\) survives.
- **Complexity:** A characterization, not a fast support-search algorithm.
- **Primitive/relevance:** Direct prior formulation of the first-index identity and the coprime-index obstruction.
- **Status:** **VERIFIED.** A prior source for the stronger exact residue \(\binom Np\equiv N/p\bmod N\) was **UNVERIFIED**; its proof in the brief remains valid.

## 27. Wilson-factorial folklore: correct the endpoint claim

**Claim audited:** “Computing \((N-1)!\bmod N\) is as hard as factoring.”

- **Status:** False for this exact input/output task; historical attribution of that phrasing is **UNVERIFIED**.
- **Elementary statement:**
  \[
  (N-1)!\equiv
  \begin{cases}
  -1\pmod N,&N\text{ prime},\\
  2\pmod4,&N=4,\\
  0\pmod N,&N>4\text{ composite}.
  \end{cases}
  \]
- **Proof for composites:** Write \(N=ab\), \(1<a\le b<N\). If \(a<b\), both factors occur in the factorial. If \(a=b\ge3\), the distinct terms \(a,2a<N\) have product \(2N\).
- **Input/complexity:** Binary \(N\); the residue follows from polynomial-time primality testing and the \(N=4\) exception. [Primary primality theorem](https://www.microsoft.com/en-us/research/wp-content/uploads/2016/02/primality_journal.pdf).
- **Relevant stronger interface:** Arbitrary binary cutoff \(K\mapsto K!\bmod N\), or just its unit status. Lipton’s reduction and BGS’s bounded-divisor search address that interface.
- **Relevance:** The endpoint factorial loses the information needed for the prefix search.

## 28. Agrawal–Biswas: formal PIT over unknown composite modulus

**Source:** Manindra Agrawal, Somenath Biswas, *Primality and Identity Testing via Chinese Remaindering*. Author manuscript dated 21 February 2003; JACM 50(4) (2003), 429–443. [Primary PDF](https://cse.iitk.ac.in/users/manindra/algebra/identity.pdf).

- **Problem/input:** Arithmetic circuit of size \(s\) for \(P(X_1,\ldots,X_v)\) over \(\mathbb Z/m\mathbb Z\), degree bounds \(d_i\), binary \(m\), error parameter \(\epsilon\).
- **Statement:** **Theorem 4.8:** Algorithm C tests formal identity, with false-zero probability at most \(\epsilon\), using
  \[
  \widetilde O\!\left(s^5v^5(sv+1/\epsilon)(\log m)^3\right)
  \]
  time and the stated logarithmic-in-degree randomness.
- **Hypotheses:** \(m\) need not be prime or factored. Division-free circuit evaluation uses explicit low-degree polynomial quotients.
- **Why no hidden prime input:** **Lemma 4.7** reduces soundness analytically to a prime-power component. Algorithm C tries auxiliary primes up to its specified polynomial bound instead of learning that hidden prime.
- **Primitive/relevance:** Randomized **formal** zero testing for compact circuits over \(R_N\) is already available. It does not construct truncations or binary sections.
- **Status:** **VERIFIED from indexed primary text; the PDF’s ordinary text extraction was garbled.**

## 29. Bernstein AKS notes and “constructive AKS”

**Source:** Daniel J. Bernstein, *An exposition of the Agrawal–Kayal–Saxena primality-proving theorem*, version identified as 10 August 2002. [Author PDF URL](https://cr.yp.to/papers/aks-20020810.pdf).

- **Access:** Author URL was located but could not be fetched. Full theorem statements, numbering, and exact hypotheses are **UNVERIFIED**.
- **Problem/representation:** AKS-style primality criteria using explicit polynomial quotient rings; exact consulted full-text version unavailable.
- **Primitive/relevance:** Do not cite these notes as establishing polynomial-time factor extraction from failed AKS identities.
- **Search result:** No verified primary theorem called “constructive AKS” was found that converts general AKS compositeness detection into polynomial-time factoring.
- **Usable verified replacement:** AKS itself specifies where factors can be exposed by small GCDs; Agrawal–Biswas supplies composite-ring formal PIT. Neither implies the missing support/prefix extraction operation.

## 30. Oznovich–Volk 2025: high order or a factor

**Source:** Ziv Oznovich, Ben Lee Volk, *On Deterministically Finding an Element of High Order Modulo a Composite*. arXiv:2506.07668v3, 11 October 2025. [Primary PDF](https://arxiv.org/pdf/2506.07668v3).

- **Problem/input:** Binary composite \(N\), target order \(D\).
- **Statement:** **Theorem 1.1:** for \(D\ge N^{1/6}\), deterministically find an element of order at least \(D\), or a nontrivial factor, in \(D^{1/2+o(1)}\) time.
- **Extension:** The \(r\)-power-divisor setting permits \(D\ge N^{1/(6r)}\), with the corresponding alternative output.
- **Hypotheses:** No supplied factorization or group order. The threshold on numeric \(D\) is essential to this version.
- **Mechanism:** Accumulate orders of small elements. Failure to separate prime components supplies congruence restrictions on every prime factor; lattice methods exploit those restrictions.
- **Primitive/relevance:** A rigorously computable order-threshold certificate or factor. It does not supply exact large orders or informative dual-lattice samples in polynomial time in \(n\).
- **Status:** **VERIFIED; superseded in target-order range by the next entry.**

## 31. Harvey–Hittmeir 2026: unrestricted target-order range

**Source:** David Harvey, Markus Hittmeir, *Deterministic methods for finding elements of large multiplicative order*. arXiv:2601.11131v2, 5 June 2026. [Primary text](https://arxiv.org/html/2601.11131v2).

- **Problem/input:** Binary integers \(N\ge3\), \(1\le D<N-1\).
- **Statement:** **Theorem 1.1:** deterministically return \(\alpha\in(\mathbb Z/N\mathbb Z)^\times\) with \(\operatorname{ord}_N(\alpha)>D\), or a nontrivial divisor of \(N\), in
  \[
  O\!\left(
  \frac{\sqrt D\log D}{\sqrt{\log\log D}}\log N
  \right)
  \]
  bit operations, with the paper’s small-\(D\) convention.
- **Hypotheses:** No lower bound \(D\ge N^\eta\); no known factorization. On prime \(N\), the output must be the large-order element.
- **Mechanism:** Smooth-number density makes the accumulated common order grow sufficiently fast. The final factor search uses an arithmetic progression.
- **Primitive/relevance:** For polynomially bounded \(D\), this is a polynomial-time certified order-threshold-or-factor routine over the unknown composite modulus. Large order alone does not resolve support positions or supply character phases.
- **Status:** **VERIFIED.** The theorem improves a subroutine; it does not itself claim a new general factoring exponent.

## 32. Umans–Wang 2025: compressed divisibility covers

**Source:** Chris Umans, Siki Wang, *A number-theoretic conjecture implying faster algorithms for polynomial factorization and integer factorization*. arXiv:2511.10851v1, 13 November 2025. [Primary PDF](https://arxiv.org/pdf/2511.10851v1).

- **Problem/input:** Factor binary \(N\) using a structured sequence \(A_1,\ldots,A_k\); put \(B=\lfloor\sqrt N\rfloor\).
- **Statement:** **Theorem 5.2:** if every integer at most \(B\) divides \(\prod A_i\), interval products modulo \(d\le N\) cost \(\widetilde O(\log d\,B^\gamma)\), and each \(A_i\)’s prime factors can be produced in \(\widetilde O(B^\gamma)\), then factoring costs
  \[
  \widetilde O(N^{\gamma/2}\log k).
  \]
- **Conditional improvement:** **Theorem 5.5** assumes the **Strong Prefactored \((\alpha,\beta)\)-Divisor Conjecture** and claims \(\widetilde O(N^{\max(\alpha,\beta)/2+o(1)})\). The optimal proposed \(\alpha=\beta=1/3\) gives exponent \(1/6\).
- **Hypotheses:** Structured sets \(S,T\), bounded-size differences \(s-t\), divisor coverage, and efficient factorization of those differences. Existence of a short covering product alone is insufficient.
- **Primitive/relevance:** Very close prior formulation of “compressed divisibility object plus efficient interval extraction.” **VERIFIED conditional statements; conjecture unresolved.**

## 33. Hittmeir 2023: Smooth Subsum Search

**Source:** Markus Hittmeir, *Smooth Subsum Search: A heuristic for practical integer factorization*. arXiv:2301.10529v2, 11 July 2023. [Primary text](https://arxiv.org/html/2301.10529v2).

- **Problem/input:** Binary \(N\), factor base, and modular roots of \(f(X)=(X+\lceil\sqrt N\rceil)^2-N\) modulo known small primes.
- **Result:** Sections 3–4 give an explicit heuristic smoothness-candidate generator and computational comparisons; no theorem there proves a new general factoring exponent.
- **Mechanism:** Chinese remaindering expresses candidates as subsums satisfying selected small-prime divisibility constraints. Search for small representatives relative to the selected modulus, then test residual smoothness and perform ordinary relation processing.
- **Hypotheses:** Practical smoothness behavior and parameter choices; modular roots concern known factor-base primes.
- **Complexity variables:** Factor-base sizes, selected subset size, candidate generation and filtering costs.
- **Primitive/relevance:** Produces candidates with deliberately imposed divisibility, offering an independent arithmetic-search mechanism. It does not compute the brief’s prefix predicate.
- **Status:** **VERIFIED as a heuristic algorithm; polynomial-time or improved asymptotic general factoring claim UNVERIFIED.**

## 34. Stănică–Mulder–Hittmeir 2026: exact sieve-set limitations

**Source:** Pantelimon Stănică, Erik Mulder, Markus Hittmeir, *Multi-target hyperbolic sieves and elliptic trace obstructions*. arXiv:2606.13018v2, 5 October 2026. [Primary text](https://arxiv.org/html/2606.13018v2).

- **Problem/input:** Known auxiliary odd prime \(\ell\nmid N\); sieve candidates for \(ap+q\bmod\ell\), where \(N=pq\).
- **Representation:**
  \[
  H_a(N;\ell)=\{ax+Nx^{-1}:x\in\mathbb F_\ell^\times\}.
  \]
- **Statements:** **Theorem 3.12:**
  \[
  K(A,cA)=-1-\chi(A)t_c,
  \]
  relating the relevant quartic character sum to an elliptic-curve trace. **Corollary 3.16:**
  \[
  \left||H_a\cup H_b|-3\ell/4\right|
  \le(2\sqrt\ell+7)/4.
  \]
- **Hypotheses:** Distinct nonzero \(a,b\); known field \(\mathbb F_\ell\). Stronger proposed uniform bounds fail in supplied counterexamples.
- **Complexity:** A local sieve-analysis result; no new complete-factorization time bound.
- **Primitive/relevance:** Explicit public residue filters, together with quantitative limits on batching several target forms. Useful for evaluating novelty of quotient/congruence sketches. **VERIFIED.**

## 35. Boneh–Durfee–Howgrave-Graham: large prime-power divisors

**Source:** Dan Boneh, Glenn Durfee, Nick Howgrave-Graham, *Factoring \(N=p^rq\) for Large \(r\)*. CRYPTO ’99, LNCS 1666, 326–337; author-uploaded full paper consulted. [Author record](https://crypto.stanford.edu/~dabo/pubs/abstracts/prq.html), [primary author upload](https://www.researchgate.net/publication/225776879_Factoring_N_p_r_q_for_Large_r).

- **Problem/input:** Binary \(N=p^rq\), supplied \(r,c\), with \(q<p^c\).
- **Statement:** **Theorem 2:** recover \(p\) deterministically in
  \[
  2^{\frac{c+1}{r+c}\log_2p}\,O(\gamma),
  \]
  where \(\gamma\) is LLL time for dimension \(O(r^2)\), entries of \(O(r\log N)\) bits; polynomial space.
- **Hint interface:** **Lemma 1:** an approximation \(P\) satisfying
  \[
  |P-p|<p^{1-c/(r+c)-2r/d}
  \]
  suffices using a dimension-\(d\) lattice.
- **Restricted polynomial-time family:** Fixed \(c\), \(r=\Theta(\log p)\).
- **Primitive/relevance:** Decode a coarse factor approximation when multiplicity is large; exhaustive guessing of the remaining required leading bits is explicitly charged.
- **Status:** **VERIFIED.** This does not cover ordinary balanced semiprimes, where \(r=1\).

## 36. Pollard \(p-1\): smooth order as sufficient partial structure

**Source:** J. M. Pollard, *Theorems on factorization and primality testing*. Proc. Cambridge Philos. Soc. 76 (1974), 521–528. [Primary publisher record](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/theorems-on-factorization-and-primality-testing/6762E84DBD34AEF13E6B1D1A8334A989).

- **Access status:** Publisher extract opened; full paper unavailable. Original numbered theorem and original cost statement **UNVERIFIED**.
- **Exact elementary interface:** For a known exponent \(E\) and unit \(a\bmod N\),
  \[
  p-1\mid E\Longrightarrow p\mid a^E-1.
  \]
  A factor follows if \(1<\gcd(a^E-1,N)<N\).
- **Restricted-family hypothesis:** Taking \(E=\operatorname{lcm}(1,\ldots,B)\) succeeds when the relevant prime-power divisors of \(p-1\) are covered and another prime component does not also become \(1\).
- **Derived cost:** Binary exponentiation costs \(O(\log E)\) modular multiplications; \(\log E=O(B)\), plus exponent construction and GCDs.
- **Primitive/relevance:** A known multiple of a hidden component order is usable information. Smoothness alone must be strong enough at the prime-power level; simultaneous annihilation of every component gives an unhelpful GCD \(N\).

## 37. May–Ritzenhofen: implicit shared-bit hints

**Source:** Alexander May, Maike Ritzenhofen, *Implicit Factoring: On Polynomial Time Factoring Given Only an Implicit Hint*. PKC 2009; full proceedings paper. [Primary PDF](https://www.iacr.org/archive/pkc2009/54430001/54430001.pdf).

- **Problem/input:** Two different RSA moduli \(N_i=p_iq_i\); promise that \(p_1,p_2\) share \(t\) least significant bits. The common bits themselves are not supplied.
- **Statement:** **Theorem 5:** if \(q_i\) have \(\alpha\) bits and
  \[
  t>2(\alpha+1),
  \]
  both moduli can be factored in quadratic time.
- **Representation/hypotheses:** Odd RSA factors permit inversion modulo \(2^t\). A two-dimensional lattice contains \((q_1,q_2)\); Gauss reduction and the stronger inequality give the rigorous result.
- **Multiple-modulus qualification:** **Theorem 7** uses \(t\ge k\alpha/(k-1)\), but depends on **Assumption 6** identifying the desired shortest vector; it is not unconditional.
- **Primitive/relevance:** A concrete correlated-information format that suffices without revealing the common bit string. The rigorous two-modulus regime is substantially unbalanced; do not transfer it to two ordinary balanced RSA moduli. **VERIFIED.**

<a id="38-sica-factoring-with-hints-can-require-exponentially-many-hints"></a>

## 38. Sica recovers a semiprime from supplied factorizations of neighboring integers

**Source:** Francesco Sica, *Factoring with Hints*. arXiv:0912.1585v6, last revised 8 August 2017; downloaded PDF internally dated 26 October 2018. [Record](https://arxiv.org/abs/0912.1585v6), [primary PDF](https://arxiv.org/pdf/0912.1585v6).

- **Problem/input:** Binary semiprime \(N=pq\), plus complete factorizations of integers near \(N\).
- **Statement:** **Theorem 1:** for arbitrary \(\epsilon>0\), factorizations of \(O(N^{1/3+\epsilon})\) nearest integers suffice to recover \(p,q\) in \(O(N^{1/3+\epsilon})\) bit operations.
- **Hypotheses/representation:** Explicit neighboring-integer factorizations; their acquisition is external to the recovery theorem.
- **Complexity variables:** Numeric \(N\), number of hints, and bit-operation recovery cost. This is exponential in the original bit length \(n\).
- **Primitive/relevance:** A downstream decoder for a precisely specified arithmetic hint collection. It does not justify treating a short description of neighboring factorizations as access to those factorizations.
- **Status:** **VERIFIED theorem; the record/PDF date discrepancy is preserved rather than resolved.**

## 39. Consequences for the project’s exact interfaces

These are deductions from the verified interfaces above, not literature priority claims.

- **Binary sections:** If the sections selected along a path can be **uniformly constructed as polynomial-size division-free circuits over \(R_N\)**, Agrawal–Biswas supplies the needed randomized formal zero tests. Amplify across \(O(n)\) adaptive decisions. Thus compact, efficient section construction is a sufficient remaining primitive; a separate new composite-ring PIT theorem is unnecessary.
- **Order of vanishing:** For degree bound \(D\), reversal gives
  \[
  \operatorname{ord}_0P=D-\deg(X^DP(X^{-1})).
  \]
  Gatewise reversal with syntactic degree bounds yields a polynomial-size division-free circuit, including over composite rings. This connects valuation queries to semantic degree queries, but supplies no efficient degree algorithm.
- **Factorial prefixes:** BGS already solves the exact bounded-divisor task with square-root dependence on cutoff length. Lipton and Umans–Wang already formulate extraction from compressed divisibility products.
- **Novelty boundary:** A substantive advance would be an efficient new section/truncation representation, a cheaper exact unit predicate, or an efficiently produced hint matching a verified decoder—not another equivalence between factorial prefixes and factoring.

## Primitive provided / assumption / complexity variable / relevance to our support-index or prefix-predicate problem

| Source | Primitive provided | Assumption | Complexity variable | Relevance |
|---|---|---|---|---|
| AKS | Folded polynomial identities | Explicit small quotient degree | \(\log N,r\), shifts | Compositeness; no original support index |
| BGS Lemma 13 | Bounded-divisor decision and extraction | Unknown composite modulus allowed | \(\sqrt b,\log N\) | Direct prefix-predicate baseline |
| Harvey | Batched hidden-prime collisions | Unconditional | Numeric \(N\), explicit list sizes | Factor extraction from aggregate congruences |
| HH 2021 | Sieved collision search | Unconditional | \(N^{1/5}\), logarithms | Public residue restrictions |
| Sparse | Partial/full sparse support recovery | Field, sparsity; some bounds heuristic | \(L,T,\log D,\log q\) | Requires a genuinely small support interface |
| Tal | Factorial ratios and factorial residues | Known prime; suitable divisor/character data | \(p,q,k,r\) | Known-prime recurrence lead |
| Coppersmith | Approximation-to-factor decoding | Sufficient contiguous known bits | \(\log N\), lattice dimension | Precise downstream hint target |
| Regev | Relation decoding from dual samples | Accurate uniform samples; short useful relation | \(d,m,\delta,T,\det\mathcal L\) | Decoder interface; acquisition remains |
| Pilatte | Short-basis existence | Modified random-prime generators | \(d,r,\log N\) | Removes structural heuristic |
| EG Lemma 2 | Recover short-vector-containing sublattice | All samples accurate; uniform dual cosets | \(d,m,\delta,T\) | Explicit classical postprocessing contract |
| Gao | Informative second lattice vector | Specified rank-three construction and ranges | \(N,m,X,\beta\) | Avoids a known trivial relation |
| Cleve | Oracle query lower bound | Opaque permutation-power oracle | Label/exponent lengths | Model-specific limitation |
| Lipton 1994 | Many-root/factoring connection | Exact full hypotheses **UNVERIFIED** | Root count, SLP length | Strong novelty predecessor |
| Lipton 2009 | Factorial-GCD binary search | Available short factorial computations | Cutoff bit length; query cost | Direct prefix reduction |
| Shub–Smale | Factorial-multiple hardness implication | Constant-free arithmetic model | \(\tau(t!)\), \(\log t\) | Distinguishes exact values from multiples |
| Bürgisser | Factorial/permanent complexity implications | Constant-free model; GRH for stated extension | Circuit sizes | Conditional representation barrier |
| Cheng factorials | Short divisibility-cover SLP | Smoothness conjecture | \(\exp(O(\sqrt{\log t\log\log t}))\) | Extra factors prevent exact unit testing |
| Cheng torsion | Root-count/torsion connection | WL-conjecture over number fields | \(L(f),d,[K:k]\) | Related structural complexity |
| ABKPM | Degree-to-sign reduction | Integer SLP model | Description/query length | Semantic degree is substantial |
| Koiran–Perifel | Coefficient/degree classifications | Fields; full numbered details partly **UNVERIFIED** | Circuit size, characteristic | Generic complexity context |
| FMM | Coefficient-zero classifications | Integer circuits; specified restrictions | Circuit and monomial size | Coefficient access can be hard |
| Kayal–Saha | Restricted valuation bound | Characteristic zero radical sums | Number of summands, explicit degree | Prefix certificates for a limited class |
| Perrucci–Sabia | Real-root NP-hardness | Integer SLP, real roots | SLP length | Different from fixed-point valuation |
| Division and Truncation | Compact low-denominator-degree truncations | Field; denominator degree charged | \(s,d_h,\log d\) | Closest representation-closure lead |
| Sparse-power reduction | Coefficient-nonzero NP-hardness | Nonnegative integer coefficients | Sparse encoding, binary exponents | No automatic composite-ring transfer |
| OEIS/Sykora | Least surviving binomial index | All \(N>1\) | Characterization only | Seed-index observation already recorded |
| Wilson endpoint audit | \((N-1)!\bmod N\) | Primality test | \(\log N\) | Endpoint is easy; variable cutoff matters |
| Agrawal–Biswas | Formal PIT over \(\mathbb Z/m\mathbb Z\) | Compact arithmetic circuit | Circuit size, \(\log m,\epsilon^{-1}\) | Already supplies randomized section zero test |
| Bernstein notes | AKS exposition | Full text **UNVERIFIED** | **UNVERIFIED** | No verified factor-extraction theorem |
| Oznovich–Volk | High-order element or factor | \(D\ge N^{1/6}\) | \(D^{1/2+o(1)}\) | Earlier certified-order interface |
| HH 2026 | High-order element or factor | Any \(1\le D<N-1\) | \(\sqrt D,\log D,\log N\) | Useful with polynomial target order |
| Umans–Wang | Extract factors from interval-product covers | Fast intervals and factorable leaves | \(N^{\gamma/2},\log k\) | Very close compressed-product formulation |
| Smooth Subsum Search | Constrained smoothness candidates | Heuristic performance | Factor base and search sizes | Independent arithmetic-search route |
| Hyperbolic sieves | Exact residue filters and union bounds | Known auxiliary prime field | \(\ell\), target count | Audits information retained by congruence sketches |
| BDHG | Approximation decoding for \(p^rq\) | Large multiplicity; bounded cofactor size | \(r,\log N\), guessed bits | Restricted polynomial-time family |
| Pollard \(p-1\) | Component-order annihilation | Suitable smooth order; separation | \(B,\log E,\log N\) | Known annihilating exponent suffices |
| May–Ritzenhofen | Decode implicit shared LSBs | Precise imbalance/shared-bit bounds | Modulus length, shared-bit count | Concrete correlated-hint format |
| Sica | Decode neighboring factorizations | Explicit large hint collection | \(N^{1/3+\epsilon}\) | Hint acquisition cannot be omitted |