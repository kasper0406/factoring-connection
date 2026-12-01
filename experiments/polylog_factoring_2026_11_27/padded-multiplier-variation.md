# How often a moving multiplier supplies the missing square

Let $N=pq$ with distinct odd primes, $s=\min(p,q)$, $U=(N-1)/2$, and $d=|4k|_N$ for a unit scale. Write $|x|_N$ for distance to the nearest multiple of $N$. If $u\equiv1\bmod p,\ u\equiv-1\bmod q$, put $e=|ud|_N$. A positive odd candidate $m$ corrects the public triangle predictor exactly when $d^2-Nm=e^2$ and $e<d$. Each hit gives a factor. The bounds below allow the candidate to change at every distance and the input to determine its formula. [Odd-multiple criterion and its relation to Lehman's method](padded-quarter-odd-multiples.md)

## A bound in terms of variation

Define $V=\sum_{d=1}^{U-1}|m(d+1)-m(d)|$. For any $R\ge1$, the number of folded unit distances at which the candidate hits is at most
$$
R+2+\frac{2\sqrt2}{s}
\left(U+\frac{U^2+NV}{2R}\right).
$$
In particular, suppose the prime ratio is bounded and $V\le N L$ for $L\ge1$. Taking $R$ of order $N^{3/4}\sqrt L$ gives $O(N^{3/4}\sqrt L)$ hits. Each distance is associated with at most two eligible primes $\ell\in(N,2N)$. Thus a polynomial number of such candidate functions with $L$ polynomial in the bit length can correct only a vanishing fraction of those prime queries, even if every covered scale is prime-eligible. The bound includes choices with polynomially many monotone pieces and values in $[0,N]$. [Prime-padding map](fixed-quarter-prime-padding.md) · [Prime number theorem](https://dlmf.nist.gov/27.12)

To prove it, multiplication by $u$ permutes the folded units, so there are at most $R$ distances giving $e<R$. The remaining pairs $(d,e)$ lie on two lattices $e=\pm ud\bmod N$. Within each lattice two distinct points have Euclidean separation at least $s/\sqrt2$. Indeed the sum and difference of the coordinate displacements are multiples of opposite primes, and at least one is nonzero. On the hit points in one lattice, ordered by increasing $d$, the total variation of $e^2=d^2-Nm(d)$ is at most $U^2+NV$. Because $e\ge R$, the total variation of $e$ is at most $(U^2+NV)/(2R)$. Joining the points in order gives a path of length at most this quantity plus $U$. Dividing by the separation, adding one for its first point and summing over the two lattices proves the bound.

## Rounded schedules with a smoother square root

Here is a stronger bound for approximations to the multiplier, including a short scan below $\lfloor d^2/N\rfloor$. Suppose every candidate tried at $d$ satisfies $|m-M(d)|\le J$ for a common real profile $M$, where $0\le J\le N$. Suppose that $r_0(d)=\min(U,\sqrt{\max(0,d^2-NM(d))})$ has at most $K$ monotone pieces. On balanced inputs the whole window gives at most
$$
O\!\left(\sqrt{NJ}+K\sqrt N\right)
$$
hit distances. The choice among candidates within each window can otherwise depend arbitrarily on the input and the distance.

Every hit has $|e-r_0(d)|\le W=\sqrt{NJ}$, including when the untruncated radicand is negative. Within each monotone piece join its profile points by straight segments, then take a vertical band of width $2W$ around that graph. The total band area is at most $2WU$ since the pieces have disjoint interiors on the distance axis. Each graph has length at most $2U$, so the total boundary length is $O(K(N+W))$, including vertical ends and single-point pieces. Around each hit of one lattice draw a disk of radius $s/4$. These disks have disjoint interiors. Every part of a disk extending outside its band is within $s/4$ of the boundary. Covering the boundaries at spacing $s/4$ adds area $O(Ks(N+W)+Ks^2)$. Divide by a disk area and use $s\asymp\sqrt N,\ W\le N$, then sum over the two lattices. This applies to $M(d)=d^2/N$ with $K=1$, and to a fixed-degree rational profile on intervals away from its poles, by splitting at the critical points and clipping thresholds.

## The variation exponent can be attained

On the full unit grid the $N^{3/4}$ exponent for $V=O(N)$ is sharp. Consider primes with a bounded gap $g=q-p$. There are infinitely many such pairs by Maynard's theorem. Write $S=p+q$ and $T=\lfloor N^{3/4}\rfloor$. For large $N$ in this family, $S=2\lceil\sqrt N\rceil$ and $g=\sqrt{S^2-4N}$ are public. In particular Fermat's method already factors these examples. [Maynard, *Small gaps between primes*](https://annals.math.princeton.edu/2015/181-1/p07) · [Lehman, *Factoring large integers*](https://doi.org/10.1090/S0025-5718-1974-0340163-2)

Take $w(d)=\min(T,|Sd|_{gN}/g)$, and use the greatest odd integer at most $(d^2-w(d)^2)/N$, clamped below at 1. The folded wave has period $gN/S$ on the real $d$-axis. During each period $w^2$ rises and falls once by at most $T^2$. Thus its contribution to the multiplier variation is $O((1+S/g)T^2/N)=O(N)$. The $d^2/N$ term has variation $O(N)$, and rounding adds at most 2 per step.

Now $gu\equiv S\bmod N$. For $d=gh$ with $Sh=tN+v,\ 0\le v\le T$, we have $e=v=w(d)$ for large $N$. Choose odd $t$ with $S/(3g)\le t\le 2S/(5g)$. There are $\Theta(S/g)$ such $t$, each giving $\Theta(T/S)$ integers $h$. These give distinct even $d$ between $N/4$ and $N/2$, and odd $e<d$. Such $d$ are units, since a nonunit would give $e=d$. The exact positive odd multiplier is therefore tried at $\Omega(T/g)=\Omega(N^{3/4})$ distances. This sharpness statement is for all unit distances. It gives no lower bound for eligible prime paddings.

On $N=1009\cdot1013$, the rounded $d^2/N$ rule hit at 714 folded distances, corresponding to 114 eligible primes. The bounded-gap example hit at 7,789 distances and 1,108 eligible primes, with measured total variation 727,624. The check exercises four factorizations, tests each public square directly, and verifies every positive result by gcd. Schedules with large variation outside smooth windows and algorithms predicting the bit without an explicit square witness remain open. [Reproducible checks](check_padded_multiplier_variation.py)
