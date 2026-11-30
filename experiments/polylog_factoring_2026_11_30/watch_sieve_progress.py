"""Read a CADO log stream on stdin and emit structured progress events for a chooser."""

from collections import deque
import json
from pathlib import Path
import re
import sys


def events(lines):
    recent = deque(maxlen=4)
    finished = 0
    for line in lines:
        match = re.search(r"Found (\d+) relations in '([^']+)', total is now (\d+)/(\d+)", line)
        if match:
            count, filename, total, target = match.groups()
            recent.append(int(count))
            finished += 1
            yield dict(event='sieve_unit', completed=finished, file=Path(filename).name,
                       reports=int(count), recent_reports=list(recent),
                       total=int(total), target=int(target))
            continue
        match = re.search(r'(\d+) unique relations remain in total', line)
        if match:
            yield dict(event='deduplicated', unique=int(match[1]))
            continue
        match = re.search(r'After purge, (\d+) relations with (\d+) primes remain with '
                          r'(?:weight (\d+) and )?excess (-?\d+)', line)
        if match:
            rows, cols, weight, excess = match.groups()
            yield dict(event='purged', rows=int(rows), columns=int(cols),
                       weight=int(weight) if weight else None, excess=int(excess))
            continue
        match = re.search(r'Info:Filtering - Singleton removal: (Have enough relations|Not enough relations)', line)
        if match:
            yield dict(event='filter_decision', enough=match[1]=='Have enough relations')
            continue
        match = re.search(r'Info:Filtering - Merging: (Merged matrix has .*)', line)
        if match:
            yield dict(event='matrix', summary=match[1].strip())
            continue
        match = re.search(r'Info:Square Root: Factors: ([\d ]+)$', line)
        if match:
            yield dict(event='factors', factors=[int(n) for n in match[1].split()])
            return


if __name__ == '__main__':
    for event in events(sys.stdin):
        print(json.dumps(event), flush=True)
