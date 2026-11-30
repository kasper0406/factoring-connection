"""Incremental graph nullity for deduplicated NFS rows with at most two large ideals."""

from dataclasses import dataclass, field


def coordinate_and_factors(line):
    point, rational, algebraic = line.split(':')
    return tuple(map(int, point.split(','))), (rational, algebraic)


LIMITS = (2500000, 3400000)


class Graph:
    def __init__(self):
        self.parent = {}

    def root(self, key):
        first = key
        while self.parent.get(key, -1) >= 0:
            key = self.parent[key]
        if first != key:
            self.parent[first] = key
        return key

    def add_edge(self, x, y):
        x, y = self.root(x), self.root(y)
        if x == y:
            return 1
        a, b = self.parent.get(x, -1), self.parent.get(y, -1)
        if a > b:
            x, y, a, b = y, x, b, a
        self.parent[x], self.parent[y] = a+b, x
        return 0


@dataclass
class Rows:
    bad: int
    limits: tuple = field(default=LIMITS, kw_only=True)
    seen: set = field(default_factory=set)
    graph: Graph = field(default_factory=Graph)
    raw: int = 0
    usable: int = 0
    bad_rows: int = 0
    degrees: list = field(default_factory=lambda: [0, 0, 0, 0])

    def ingest(self, files, base=None, polys=None, higher_rows=None):
        for path in files:
            with path.open('rb') as source:
                for line in source:
                    if line.startswith(b'#') or not line.endswith(b'\n') or not line.strip():
                        continue
                    xy, fields = coordinate_and_factors(line.decode().strip())
                    self.raw += 1
                    if xy in self.seen or (base is not None and xy in base.seen):
                        continue
                    self.seen.add(xy)
                    a, b = xy
                    labels = set()
                    bad = False
                    for side, values in enumerate(fields):
                        norm = 1
                        for token in values.split(','):
                            if not token:
                                continue
                            p = int(token, 16)
                            if polys is not None:
                                norm *= p
                            if p <= self.limits[side]:
                                continue
                            if self.bad % p == 0:
                                bad = True
                            r = 0 if not side else (a*pow(b, -1, p)%p+1 if b%p else p+1)
                            labels.symmetric_difference_update(((p << 30) | r,))
                        if polys is not None:
                            assert norm == abs(polys[side].eval_h(a, b))
                    if bad:
                        self.bad_rows += 1
                        continue
                    self.degrees[min(len(labels), 3)] += 1
                    if not labels:
                        self.usable += 1
                    elif len(labels) <= 2:
                        x = labels.pop()
                        y = labels.pop() if labels else 0
                        if base is not None:
                            x, y = base.graph.root(x), base.graph.root(y)
                        self.usable += self.graph.add_edge(x, y)
                    elif higher_rows is not None:
                        higher_rows.append(tuple(labels))

    def stats(self):
        return dict(raw=self.raw, unique=len(self.seen), usable=self.usable,
                    degree0=self.degrees[0], degree1=self.degrees[1], degree2=self.degrees[2],
                    degree3plus=self.degrees[3], bad_rows=self.bad_rows)
