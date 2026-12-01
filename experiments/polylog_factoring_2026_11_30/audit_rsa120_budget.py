"""Rebuild progress from raw emitted relations, certify both norms, and run CADO filtering."""

import argparse
import json
from pathlib import Path
import re
import subprocess
import sys

from rsa120_rows import Rows
from bench_rsa120_budget import ARMS, read_json, write_json


def all_nullity(rows, higher):
    # Weight 1/2 equations identify columns in the same connected component;
    # the component containing the ground vertex represents the zero column.
    ground = rows.graph.root(0)
    pivots = {}
    dependencies = rows.usable
    for labels in higher:
        vector = set()
        for label in labels:
            leader = rows.graph.root(label)
            if leader != ground:
                vector.symmetric_difference_update((leader,))
        while vector:
            pivot = max(vector)
            if pivot not in pivots:
                pivots[pivot] = vector
                break
            vector ^= pivots[pivot]
        if not vector:
            dependencies += 1
    return dependencies


def native(lib, work, arm, label, src, raw, lpb=(27,28), keep=160):
    dest = src.parent
    common = work/'candidates'
    poly = common/(label+'.poly')
    renumber, free = (common/(label+ext) for ext in ('.renumber.gz','.free.gz'))
    if not renumber.exists() or not free.exists():
        subprocess.run([lib/'sieve/freerel','-poly',poly,'-lpb0',str(lpb[0]),'-lpb1',str(lpb[1]),
                        '-renumber',renumber,'-out',free,'-t','1'],check=True,capture_output=True)
    unique = dest/'renumbered'
    unique.mkdir(exist_ok=True)
    dup = subprocess.run([lib/'filter/dup2','-poly',poly,'-renumber',renumber,'-nrels',str(raw),
                          '-outdir',unique,src],capture_output=True,text=True,check=True)
    (dest/'dup.log').write_text(dup.stdout+dup.stderr)
    ren = unique/src.name
    assert ren.is_file()
    count = 0
    with ren.open('rb') as f:
        count = sum(1 for l in f if l.strip() and not l.startswith(b'#'))
    purged = subprocess.run([lib/'filter/purge','-out',dest/'purged.gz','-keep',str(keep),
                             '-t','1','-required_excess','0.0',ren,free],
                            capture_output=True,text=True)
    msg = purged.stdout+purged.stderr
    (dest/'purge.log').write_text(msg)
    matches = re.findall(r'nrows\s*=\s*(\d+)\s+ncols\s*=\s*(\d+)\s+excess\s*=\s*(-?\d+)',msg)
    if not matches:
        raise RuntimeError(msg[-2400:])
    nrows, ncols, excess = map(int, matches[-1])
    assert nrows-ncols == excess
    initial_rows, initial_cols, _ = map(int, matches[0])
    assert initial_rows >= count
    iterations = re.findall(r'iter\s+(\d+):\s+nrows=(\d+)\s+ncols=(\d+)', msg)
    if purged.returncode:
        assert 'number of rows < number of columns + keep' in msg or 'excess / ncols' in msg
    return dict(unique=count, free_relations=initial_rows-count, ready=purged.returncode==0,
                initial_rows=initial_rows, initial_columns=initial_cols,
                singleton_passes=[dict(iteration=int(i), rows=int(r), columns=int(c))
                                  for i, r, c in iterations],
                rows=nrows, columns=ncols, excess=excess)


def cold_progress(lib, work, arm, label, jobs, bad, skip_filter):
    snap = work/'cold-cutoff'
    metadata = read_json(snap/'files.json')
    captured = metadata['arms'][arm]
    folder = work/'audits'/arm/'cold'
    folder.mkdir(exist_ok=True)
    src = folder/'input.rels'
    with src.open('wb') as out:
        for job in jobs:
            name = job['file']
            if name not in captured:
                continue
            item = captured[name]
            path = work/arm/name
            if not item['complete']:
                path = snap/(arm+'-'+name)
                with (work/arm/name).open('rb') as final_stream:
                    assert final_stream.read(item['bytes']) == path.read_bytes()
            assert path.stat().st_size == item['bytes']
            with path.open('rb') as inp:
                for line in inp:
                    if line.strip() and line.endswith(b'\n') and not line.startswith(b'#'):
                        out.write(line)
    rows = Rows(bad)
    higher = []
    rows.ingest([src], higher_rows=higher)
    report = dict(start_utc=metadata['start_utc'], seconds=metadata['seconds'],
                  capture_lag_s=metadata['capture_lag_s'], stats=rows.stats(),
                  all_large_nullity=all_nullity(rows,higher))
    if not skip_filter:
        report['purge'] = native(lib,work,arm,label,src,rows.raw)
        assert report['purge']['unique']==len(rows.seen)
    return report


def audit(lib, work, arm, skip_filter=False):
    sys.path.insert(0, str(lib/'scripts'))
    from cadofactor.cadotask import Polynomials
    arm_dir = work/arm
    events = [json.loads(s) for s in (arm_dir/'log.jsonl').read_text().splitlines()]
    end = events[-1]
    assert end['event']=='end' and end['pending'] is None
    label = end['poly']
    polys = Polynomials((work/'candidates'/(label+'.poly')).read_text().splitlines())
    jobs = [e for e in events if e['event']=='sieve' and e['poly']==label]
    folder = work/'audits'/arm
    folder.mkdir(parents=True,exist_ok=True)
    src = folder/'input.rels'
    restored = None
    with src.open('wb') as f:
        for e in jobs:
            path = arm_dir/e['file']
            # The first live driver touched a placeholder if LAS was killed
            # before its output rename. Credit the complete emitted lines.
            unfinished = list(arm_dir.glob(path.name+'.tmp.*'))
            if e['partial'] and path.stat().st_size==0 and unfinished:
                assert len(unfinished)==1 and e is jobs[-1]
                path = restored = unfinished[0]
            with path.open('rb') as inp:
                for line in inp:
                    if line.strip() and line.endswith(b'\n') and not line.startswith(b'#'):
                        f.write(line)
    rows = Rows(read_json(work/'candidates.json')['choices'][label]['bad'])
    higher = []
    rows.ingest([src], polys=[polys.get_polynomial(s) for s in (0,1)], higher_rows=higher)
    if restored is None:
        assert rows.stats()==end['stats'],(rows.stats(),end['stats'])
    else:
        prefix = Rows(rows.bad)
        prefix.ingest([arm_dir/e['file'] for e in jobs[:-1]])
        assert prefix.stats()==end['stats']
        prefix.ingest([restored])
        assert prefix.stats()==rows.stats()
        del prefix
    report = dict(arm=arm, poly=label, margin_to_deadline_s=max(j['stop_s'] for j in jobs)-1800,
                  native_cpu=end['native_cpu'], stats=rows.stats(), all_large_nullity=all_nullity(rows,higher),
                  terminal_rows_recovered=rows.raw-end['stats']['raw'],
                  choices=[(e['stage'],e['selected']) for e in events if e['event']=='applied'])
    if not skip_filter:
        report['purge']=native(lib,work,arm,label,src,rows.raw)
        assert report['purge']['unique']==len(rows.seen)
    if (work/'cold-cutoff/files.json').is_file():
        bad = rows.bad
        del rows, higher
        report['including_setup'] = cold_progress(lib,work,arm,label,jobs,bad,skip_filter)
    write_json(folder/'result.json',report)
    return report


if __name__ == '__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('cado_lib',type=Path)
    cli.add_argument('work',type=Path)
    cli.add_argument('arms',nargs='*',default=list(ARMS))
    cli.add_argument('--skip-filter',action='store_true')
    args=cli.parse_args()
    for arm in args.arms:
        print(json.dumps(audit(args.cado_lib.resolve(),args.work.resolve(),arm,args.skip_filter)),flush=True)
