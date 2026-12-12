"""Integer checks for the higher-moment argument. Python 3.10+."""
from collections import Counter
from itertools import product
from math import comb


def largest(h, gap):
    bins = Counter()
    count = 1
    for j in range(-h, h+1):
        bins[j % (1 << gap)] += count
        count = count * (h-j) // (h+j+1)
    return max(bins.values())


def check_triples():
    probs = [largest(5, d) for d in range(1, 6)]
    assert probs == [512, 272, 252, 252, 252]
    worst = max(probs[i-1]*probs[j-1] for i,j in product(range(1,6),repeat=2)
                if i+j >= 4)
    assert worst == 126*1024 < 1024**2//8
    print("triple residue numerators /1024", probs)
    for n in range(1, 6):
        peak = 0
        for offsets in product(range(3), repeat=n):
            # Directly count equal pairs of sums of five block values.
            counts = {0: 1}
            for j, a in enumerate(offsets):
                weight = 1 << (3*j+a)
                nxt = Counter()
                for x, mult in counts.items():
                    for k in range(6):
                        nxt[x+k*weight] += mult*comb(5, k)
                counts = nxt
            energy = sum(t*t for t in counts.values())
            pairs = (n-1)//2
            assert energy <= 1024**(n-pairs)*126**pairs
            peak = max(peak, energy)
        print(f"digits={n} orientations={3**n} max_tenth_moment={peak}/{1024**n}")


def main():
    check_triples()
    for g, h in [(2, 16), (3, 256), (4, 4096)]:
        assert all((largest(h,d) << (d+1)) <= 3 << (2*h)
                   for d in range(1, 2*g))
        print(f"uniform residue condition passes for g={g}, h={h}")


if __name__ == "__main__":
    main()
