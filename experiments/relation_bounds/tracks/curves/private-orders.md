# Certifying a private square part and a limit of the order test

**13 December 2026. Proposed unconditional results.** The
[overlap test](fourth-square.md) gives a lower bound for a square
divisor **if** a completion exists. Here we certify the opposite
bound on three individual rows. Their private parts are squarefree.

| Input | Anchor $i$ | Bits of $C_i$ | Required $s_i^2$ | Actual $s_i^2$ |
|---|---:|---:|---:|---:|
| RSA-280 | $12322$ | 367 | $\ge 2^{87}$ | 1 |
| RSA-1024 | $-51050$ | 420 | $\ge 2^{150}$ | 1 |
| RSA-1024 | $34738$ | 435 | $\ge 2^{150}$ | 1 |

These are selected cases. They include both RSA-1024 anchors
requiring degree seven in the previous search and the only RSA-280
anchor requiring more than degree two. **Each is excluded with any
choice of the other anchors in the window and one outside row.**
We did not survey the frequency of successful certificates over
the entire RSA data set.

The method uses classical order constraints on prime divisors.
Section 4 gives a limitation even if we let the test choose any
number of constraints adaptively. For two comparably sized prime
factors, if the degree is at most the bit length raised to a fixed power
$c<1$, the fraction of inputs this test can certify falls as a
power of the input magnitude.

## 1. What has to be proved?

For a [challenge input](rsa-open.txt) $N$, write $x=\lfloor\sqrt N\rfloor$,
$R_i=(x+i)^2-N$, $W=2^{16}$ and $H=2^{80}$. For $|i|\le W$, let $C_i$
be $|R_i|$ after removing all powers of primes shared with any
other row in $[-W,W]$. Write $C_i=d_i s_i^2$ with $d_i$ squarefree.
In any absolute square product of distinct rows with just one outside
offset $W<|u|\le H$, every included anchor must have $d_i\mid R_u$.
The earlier bound on $\gcd(C_i,R_u)$ forces the fourth column above.

Write $C_i=Pn$. For RSA-280 we take $P=1$. For the RSA-1024 rows
we use the following small factors, checking that they are distinct
primes and occur to exponent one.

| Offset | Factors of $P$ | Bits of $n$ |
|---|---|---:|
| $-51050$ | $176699,\ 10574623,\ 20991053$ | 355 |
| $34738$ | $6225449,\ 12761351,\ 94697819$ | 362 |

We can certify $s_i=1$ without resolving the factorisation of $n$.
It suffices to check $n$ is nonsquare by integer square root and
prove that **every prime divisor of $n$ exceeds $n^{1/3}$**. Indeed
$n$ then has at most two prime factors with multiplicity. The only
remaining case with a repeated prime would be a square. Since $P$
is squarefree and coprime to $n$, this proves the claim for $C_i$.

This uses partial factorisation of two private parts and of auxiliary
integers $n^k-1$. No factors of the challenge numbers are used.
The checks make no primality assertion about the large $n$.

## 2. A certificate for the least prime divisor

The idea of constraining prime divisors to powers of $n$ is classical.
See [H. W. Lenstra Jr., *Primality testing algorithms* (1981), §8,
especially Theorem 8.1](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1981b/art.pdf).
We spell out the particular certificate and stop at the cube root.

Take $k\ge1$, $F(Z)=Z^k+aZ+b$ monic ($a=0$ for $k=1$),
$M=n^k-1$, and a completely factored $Q>1$ dividing $M$ with
$\operatorname{ord}_Q(n)=k$. In the ring
$(\mathbb Z/n\mathbb Z)[Z]/(F)$, let $z$ be the image of $Z$.
Check the following three conditions.

1. $z^M=1$.
2. $F(z^n)=0$.
3. For every prime $q\mid Q$, the resultant of $F$ with an integer
   representative of $z^{M/q}-1$ is coprime to $n$.

**Claim.** Every prime $r\mid n$ satisfies $r\equiv n^j\bmod Q$
for some $0\le j<k$.

**Proof.** Take any root $\alpha$ of $F$ in an algebraic closure of
$\mathbb F_r$. Evaluation there respects the ring relations.
The first and third checks show that its multiplicative order divides
$M$ and does not divide $M/q$ for any $q\mid Q$. Thus it contains
the full $q$-power in $M$ for each such $q$, so $Q$ divides the order.
By the second check, taking the $n$th power carries roots to roots.
The $k$ elements $\alpha^{n^j}$ for $0\le j<k$ are distinct by the
order modulo $Q$ and exhaust the roots of $F$. Frobenius sends
$\alpha$ to a root $\alpha^r$, which must equal one of these elements.
This proves the congruence. No irreducibility assumption is needed.

Combine the lists for the different $Q$ by CRT. We use pairwise
coprime moduli in the examples and allow the exponents $j$ to vary
independently. For combined modulus $D$ let $L$ be the least integer
at least two in any surviving class. In particular residue 1 gives
$D+1$. The [certificates](order-certificates.txt) give the following
[verified results](order-checks.txt).

| Input and offset | Degrees | Bits of $D$ | Classes | Bits of $L$ | Check |
|---|---|---:|---:|---:|---|
| RSA-280, $12322$ | 1, 2, 3, 4, 5, 7 | 139 | 840 | 127 | $L^3>n$ |
| RSA-1024, $-51050$ | 1, 2 | 128 | 2 | 123 | $L^3>n$ |
| RSA-1024, $34738$ | 1, 2, 3, 6 | 130 | 36 | 124 | $L^3>n$ |

Each data line gives the input label, offset, $k,a,b$, then the
prime factors of $Q$ repeated with multiplicity. We found candidates
by partially factoring cyclotomic values $\Phi_k(n)$ and trying
small $a,b$. Search success is not assumed in the proof.

## 3. A second exclusion for the two RSA-1024 anchors

This check bypasses both the polynomial overlap bound and the
order certificates. Each prime $p$ in $P$ must divide $R_u$.
Since $p\mid R_i$, this forces
$$
 u\equiv i \quad\text{or}\quad u\equiv-2x-i\pmod p.
$$
There are eight CRT classes per anchor. In the **two signed**
outside intervals they contain respectively 493,159 and 2,570
offsets. For each anchor we verify
$$
 \gcd\left(n,\ \prod_{u\text{ in those classes},\ W<|u|\le H}
                   (u-i)(2x+i+u)\right)=1 .
$$
Every factor in the product equals $R_u-R_i$, and $n\mid R_i$.
Thus no candidate shares any prime with $n$. The nonsquare $n$
has an odd valuation, coprime to $P$ and absent from every other
anchor. This contradicts completion even without proving $n$
squarefree. The [earlier CRT test](private-primes.md#three-prescribed-sets-of-four-anchors)
fixed four anchors. Here one anchor alone suffices.

## 4. An obstruction on balanced composite cofactors

We now study the test of §2 on **independently chosen cofactors**.
Let $n=rs$ for distinct primes in $[Y,2Y)$. These $n$ are all
squarefree. Allow a test to choose any number of moduli $Q$ after
seeing $n$. Each constraint must put all prime divisors of $n$ in
the subgroup generated by $n$ modulo $Q$, with $n^k=1\bmod Q$
for some $1\le k\le K$. The test combines the residue lists and
succeeds if the first allowed integer $L\ge2$ satisfies $L^3>n$.
The bound also allows overlapping moduli with their least common
multiple as combined modulus. It does not cover deleting candidates
by other means or first splitting $n$ into smaller pieces.

**Proposed bound.** Fix $0\le c<1$ and allow
$K\le(\log Y)^{c+o(1)}$. Among all such prime pairs the fraction
that can succeed is at most
$$
 Y^{-\frac23\frac{1-c}{1+2c}+o(1)} . \tag{1}
$$
In particular, fixed degree gives $Y^{-2/3+o(1)}$.
The estimate concerns a specific certificate criterion. It says
nothing about the proportion of private parts having this shape
on the challenge inputs.

### Necessary moduli

All the constraints admit residue 1, so $L\le D+1$ where $D$
is the lcm of their moduli. Success forces
$D>n^{1/3}-1\ge T=Y^{2/3}/2$ for large $Y$.
Both prime divisors must be $k$th roots of unity modulo $Q$.
In fact
$$
\begin{aligned}
 D&\mid V=\operatorname{lcm}_{1\le k\le K,\ 0\le j<k}
            \gcd(n^k-1,r-n^j),\\
 V&\mid U=\operatorname{lcm}_{1\le k\le K}
            \gcd(r^k-1,s^k-1).
\end{aligned}
$$
For the second line, modulo the gcd in the first we have $r^k=1$
and then $s^k=1$ since $rs=n$ is invertible. We will bound the
larger event $U\ge T$ without assuming any limit on the effort to
find certificates.

### Counting one prime after the other

Fix $r$ and set $P_r=\prod_{k=1}^K(r^k-1)$. Then $U\mid P_r$.
Let $w(d)$ be the number of classes modulo $d$ satisfying the
following relaxed condition. For each prime power $\ell^e\parallel d$
the class must have order at most $K$ modulo $\ell^e$, and the orders
may differ across prime powers. Set $w(1)=1$. The function is
multiplicative by CRT. The prime $s$ satisfies this condition for
every $d\mid U$.

For a prime power $v$, the unit group is cyclic or a product of a
cyclic group and a group of order two. Hence there are at most $2j$
solutions of $z^j=1\bmod v$. Summing over possible orders gives
$$
 1\le w(v)\le 2K^2,\qquad
 w(v)\le 2K\,\tau(\varphi(v))\ll_\epsilon K v^\epsilon .
$$
The second inequality uses that each order divides $\varphi(v)$
and the elementary divisor bound. Consequently
$w(d\ell)\le 2K^2 w(d)$ for any prime $\ell$, including $\ell\mid d$.

Choose a fixed $\delta$ with $3c/(1+2c)<\delta<1$. We claim
$$
 \sum_{d\mid P_r} \frac{w(d)}{d^\delta}=Y^{o(1)}. \tag{2}
$$
Indeed the number $J$ of distinct primes of $P_r$ is at most
$\log_2 P_r=O(K^2\log Y)$. Taking the logarithm of the Euler product
and summing prime powers geometrically, for $0<\epsilon<\delta$
we get an upper bound
$$
 O_{\delta,\epsilon}\left(K\sum_{\ell\mid P_r,\ \ell\ {\rm prime}}
             \ell^{-\delta+\epsilon}\right)
 \ll_{\delta,\epsilon} K J^{1-\delta+\epsilon}.
$$
It suffices to replace the primes by the first $J$ positive integers
in the sum. This is $o(\log Y)$ since $\epsilon$ can be chosen with
$c+(1+2c)(1-\delta+\epsilon)<1$. This proves (2) uniformly in $r$.

If $U\ge T$, multiply prime factors of $U$ one at a time with
multiplicity and stop upon reaching $T$. This gives $d<T$ and a
prime $\ell\mid P_r$ with $d\ell\mid U$, $d\ell\ge T$. For these
choices there are at most $w(d\ell)(1+Y/T)$ possible values of $s$.
The last prime may overshoot $T$ by an arbitrary factor. Enumerating
it separately avoids charging that overshoot. Summing gives at most
$$
 2K^2 J(1+Y/T)\sum_{d\mid P_r,\ d<T} w(d)
 \ \le\ Y^{1/3+2\delta/3+o(1)}
$$
values of $s$ per $r$, by (2). Sum over $r$ and divide by the
$Y^{2+o(1)}$ pairs of primes in this interval, by the prime number
theorem. Letting $\delta$ approach $3c/(1+2c)$ from above proves (1).

### Where the relaxation stops helping

For $K+1<Y$, **every** pair has
$\operatorname{lcm}(1,\ldots,K+1)\mid U$. For each $2\le m\le K+1$,
Euler's theorem gives the required common power with
$k=\varphi(m)\le K$. The lcm is at least $2^{K+1}/(K+2)$.
Indeed every binomial coefficient in row $K+1$ divides the lcm,
since at each prime power the factorial valuation formula contributes
at most one to the valuation of the binomial coefficient. Use the
largest coefficient in the row. Thus at $K=\lceil\log_2 Y\rceil$
the necessary size test on $U$ alone eventually accepts all pairs.
The actual subgroup test could still fail.

The [small checks](order-checks.txt) count all unordered distinct
prime pairs. At $Y=4096$ there are 107,416 pairs. At $K=4$ the
conditions $(U+1)^3>n$ and $(V+1)^3>n$ leave 86,318 and 43,644
respectively. Neither count measures successful certificates.
The relatively large small-input counts also illustrate why (1)
should not be used numerically without controlling its error term.

### The stronger size condition also breaks down at linear degree

There is a reason to study the *positions* of the surviving classes.
For any fixed $\lambda>0$, put $K=\lfloor\lambda\log Y\rfloor$
with natural logs. For a fraction $1-o(1)$ of the prime pairs,
$$
 \log V\ \ge\ (\mathfrak A-o(1))K,\qquad
 \mathfrak A=\prod_{p\ {\rm prime}}\left(1-\frac1{p(p-1)}\right)>0.
$$
In particular $(V+1)^3>n$ for almost all pairs if
$\lambda>2/(3\mathfrak A)$. This only concerns the necessary
size condition.

**Proof.** For a prime $\ell\le K$, if $n$ is a primitive root
modulo $\ell$, then $\ell\mid V$. Take $k=\ell-1$ and write
$r$ as a power of $n$ modulo $\ell$. In this case the subgroup
contains *every* unit modulo $\ell$, so the same prime that enlarges
$V$ imposes very little restriction on its own.

Choose $r,s$ independently from the primes in $[Y,2Y)$ and discard
the negligible diagonal at the end. By the
[Siegel–Walfisz theorem](https://people.maths.ox.ac.uk/~sanders/tant/notes.pdf#page=21)
and partial summation, the two primes are individually uniform on
the units modulo any $\ell$ or $\ell\ell'$ with $\ell,\ell'\le K$
distinct primes, up to total variation $O((\log Y)^{-10})$.
Indeed these moduli are $O((\log Y)^2)$, so we can take the error
power arbitrarily large before summing over the classes. The same
estimate holds for their product. Hence the indicator of a primitive
root has mean $\varphi(\ell-1)/(\ell-1)$ up to this error, and
different indicators have covariance of the same error size by CRT.

Weighting the indicators by $\log\ell$ gives a sum bounded above
by $\log V$, with variance $O(K\log K)$ by the prime number theorem.
Its mean is $\mathfrak A K+o(K)$. For completeness, expand
$\varphi(\ell-1)/(\ell-1)=\sum_{d\mid\ell-1}\mu(d)/d$.
The terms $d>(\log K)^2$ cost at most
$K\log K\sum_{d>(\log K)^2}d^{-2}=o(K)$ by counting integers
$1<\ell\le K$ in the progression. For smaller $d$ apply
Siegel–Walfisz at scale $K$ to the log-weighted primes in
$1\bmod d$. This gives the absolutely convergent constant
$\sum_{d\ge1}\mu(d)/(d\varphi(d))=\mathfrak A$.
Chebyshev's inequality now gives the claim. This argument averages
over the two primes and assumes no primitive-root conjecture for a
fixed integer.

## 5. Reproduction and open cases

Run from this directory using Python 3.10+ and SymPy.

~~~sh
python3 check_private_orders.py > /tmp/order-checks.txt
diff -u order-checks.txt /tmp/order-checks.txt
~~~

The [checker](check_private_orders.py) reconstructs each private
part by direct gcds with every other row. It verifies all listed
primes by the [recursive order proof](check_private.py), works over
the composite modulus with monic polynomial reductions, and uses
integer resultants. It includes a composite positive control and a
prime cube at the strict boundary.

A separate check used the saved shared parts from the product tree,
a different polynomial powering implementation and determinants of
multiplication matrices for the unit tests. Direct CRT and one gcd
per original outside row reproduced both exclusions. Enumerating
prime powers of $r^k-1$ independently reproduced all pair counts.

The next question is whether the distribution of the actual
combined classes still gives a saving at degrees comparable to
the bit length, where both size tests can fail to help. On the finite
inputs we still need to handle the other anchors, especially private cofactors
that fail the order test and lack enough known prime divisors to
make the direct outside search short. There is no claim of a
general squarefreeness test or a factoring lower bound.
