"""Finite tests for long exposed gaps. Python 3.10+, no dependencies."""
from collections import Counter


def majority():
    cases = 0
    for m in range(6, 18):
        for mask in range(1 << m):
            if 3 * mask.bit_count() < 2 * m:
                continue
            for s in range(1, m // 6 + 1):
                window = (1 << (2*s)) - 1
                counts = [((mask >> j) & window).bit_count()
                          for j in range(0, m-2*s+1, 2*s)]
                assert 9 * sum(sorted(counts)[-2:]) >= 20*s
                cases += 1
    print("density >= 2/3, masks with scale checked", cases)


def periodic():
    choices = resonant = 0
    for w in range(1, 13):
        for phase in range(2*w):
            free = [(j-phase) % (2*w) < w for j in range(360)]
            for s in range(1, 33):
                step = 2*w*((s+w-1)//w)
                ends = []
                for i in range(4):
                    start = phase + i*step
                    ends.append(start+2*s)
                    assert i == 0 or start >= ends[-2]
                    win = free[start:start+2*s]
                    assert sum(win) >= s
                    assert sum(win[j] and (j == 0 or not win[j-1])
                               for j in range(len(win))) * w >= s
                assert ends[-1] <= 8*(s+w)
                choices += 1
                if s % w == 0:
                    win = free[:2*s]
                    assert sum(win) == s
                    assert sum(win[j] and (j == 0 or not win[j-1])
                               for j in range(len(win))) <= s//w + 1
                    resonant += 1
    print("periodic alignments, complete-period windows", choices, resonant)


def moments():
    tests = 0
    for mask in range(1, 1 << 9):
        k = mask.bit_count()
        runs = (mask & ~(mask << 1)).bit_count()
        points = [x for x in range(mask+1) if x & mask == x]
        assert len(points) == 1 << k
        # Direct h-fold convolution, with exact integer multiplicities.
        counts = {x: 1 for x in points}
        for h in (2, 3):
            new = Counter()
            for a, count in counts.items():
                for x in points:
                    new[a+x] += count
            counts = new
            energy = sum(v*v for v in counts.values())
            assert len(counts) <= (1 << k) * h**runs
            assert energy * (1 << k) * h**runs >= 1 << (2*k*h)
            if h == 2:
                assert energy * 4**runs <= 8**k * 3**runs
            tests += 1
    print("exact moments over nonempty nine-bit masks", tests)


if __name__ == "__main__":
    majority()
    periodic()
    moments()
