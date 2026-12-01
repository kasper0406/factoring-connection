"""Record the native output visible 30 minutes after CADO first logged startup."""

import argparse
from datetime import datetime, timezone
import os
from pathlib import Path
import re
from time import sleep, time

from bench_rsa120_budget import ARMS, DURATION, write_json


def capture(work):
    with (work/'poly/c120.log').open() as native_log:
        stamp = re.search(r'\d{4}-\d\d-\d\d \d\d:\d\d:\d\d,\d+', next(native_log))[0]
    origin = datetime.strptime(stamp, '%Y-%m-%d %H:%M:%S,%f').replace(tzinfo=timezone.utc)
    deadline = origin.timestamp()+DURATION
    dest = work/'cold-cutoff'
    dest.mkdir()
    while time() < deadline:
        sleep(min(5, max(0, deadline-time())))
    captured = {}
    opened = []
    first = time()
    for arm in ARMS:
        files = {}
        for path in (work/arm).glob('job*.rels*'):
            name = path.name.split('.tmp.')[0]
            if name == path.name:
                files[name] = dict(bytes=path.stat().st_size, complete=True)
                continue
            try:
                inp = path.open('rb')
            except FileNotFoundError:
                # LAS atomically renamed this file between the listing and open.
                files[name] = dict(bytes=(work/arm/name).stat().st_size, complete=True)
                continue
            length = os.fstat(inp.fileno()).st_size
            files[name] = dict(bytes=length, complete=False)
            opened.append((arm, name, inp, length))
        captured[arm] = files
    last = time()
    for arm, name, inp, length in opened:
        with inp:
            prefix = inp.read(length)
        assert len(prefix)==length
        (dest/(arm+'-'+name)).write_bytes(prefix)
    assert 0 <= first-deadline <= last-deadline < 0.1
    write_json(dest/'files.json', dict(start_utc=origin.isoformat(), seconds=DURATION,
               capture_lag_s=[first-deadline,last-deadline], arms=captured))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('work',type=Path)
    capture(cli.parse_args().work)
