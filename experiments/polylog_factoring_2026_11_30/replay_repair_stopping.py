"""Stop the archived quadratic repair experiment at its first certified proper gcd."""

import argparse
from collections import Counter
from itertools import tee
import json
import os
from pathlib import Path
from time import perf_counter

from check_free_relation_supply import N, dependencies, fixture_rows
from check_targeted_dependency_repair import (
    alternative_labels, collect, corrected_labels, lattice_points, old_signatures,
    square_class_points,
)
from repair_square_certificates import certificate, words


def replay(fixture, arm, gp):
    start = perf_counter()
    ordinary, free = fixture_rows(fixture)
    ordinary_labels, free_labels = old_signatures(fixture)
    old_rows = [('linear', a, b) for a, b, _ in ordinary[:2050]]
    old_rows += [('free', p, 0) for p, _, _ in free]
    old_labels = ordinary_labels[:2050] + free_labels
    archive = {(a, b) for a, b, _ in ordinary}
    source = Path(__file__).resolve().parents[1] / 'raw/smoothenum/cubic_quadratic_rows.jsonl'
    records = (json.loads(line) for line in source.read_text().splitlines())
    witnesses = next(record['witnesses'] for record in records if record.get('witnesses'))
    quads = [('quadratic', w['u'], w['v']) for w in witnesses]
    assert len(quads) == 11
    quad_labels = [corrected_labels(u, v)[0] for _, u, v in quads]
    seen = set().union(*old_labels)
    requests = set().union(*quad_labels) - seen
    assert len(requests) == 45
    lattices = sorted(requests) if arm == 'target' else alternative_labels(requests)
    permitted = seen | requests | set(lattices)
    counts = Counter()
    phase = 'base'

    def keep(points, square_classes=None):
        for offset in range(0, len(points), 4096):
            pool, work = collect(points[offset:offset + 4096], square_classes)
            counts.update(work)
            for row, labels in pool.items():
                if labels <= permitted:
                    counts['fresh_rows'] += 1
                    yield row, labels

    def stream():
        nonlocal phase
        yield from zip(old_rows, old_labels, strict=True)
        yield from zip(quads, quad_labels, strict=True)
        phase = 'square classes'
        squares, _ = square_class_points(requests, archive)
        yield from keep(list(squares), squares)
        excluded = archive | set(squares)
        phase = 'lattices'
        for label in lattices:
            counts['lattices'] += 1
            candidates, _ = lattice_points(label)
            points = [point for point in candidates if point not in excluded]
            excluded.update(candidates)
            yield from keep(points)

    rows = []
    def record_rows():
        for row, labels in stream():
            rows.append(row)
            yield row, labels

    lhs, rhs = tee(record_rows())
    signatures = words((row for row, _ in lhs), (labels for _, labels in rhs))
    for trace in dependencies(signatures):
        counts['attempts'] += 1
        cert = certificate(rows, trace, len(old_rows) + len(quads), gp)
        if cert['exact_square'] and 1 < cert['gcd_minus'] < N:
            assert N % cert['gcd_minus'] == 0
            return dict(arm=arm, split=True, phase=phase, seconds=perf_counter() - start,
                        used_quadratics=sum((trace >> (len(old_rows) + i)) & 1
                                            for i in range(len(quads))), **counts, **cert)
    return dict(arm=arm, split=False, phase=phase, seconds=perf_counter() - start, **counts)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixture', type=Path)
    parser.add_argument('arm', choices=('target', 'nearby'))
    parser.add_argument('--gp', default='gp')
    args = parser.parse_args()
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    print(json.dumps(replay(args.fixture, args.arm, args.gp)))
