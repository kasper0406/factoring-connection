"""Census a single widened cofactor band and test its relations on four archived polynomials."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
import re
import subprocess
import tempfile

from flint import fmpz
from near_miss import HEADER, factors, relation
from relation_targets import LIMITS, emitted, labels, polys_for
from rsa120_rows import Rows
from audit_rsa120_budget import all_nullity, native


def missing_partners(new_lines, old_paths, bad, *, both_sides=False):
    # A row with an odd column absent everywhere else cannot be in a dependency.
    targets = {}
    for line in new_lines:
        point, parity = labels(line.encode(),bad)
        targets[point] = {label for label in (parity or ()) if both_sides or label % (1<<30)}
    sought = set().union(*targets.values())
    primes = {label >> 30 for label in sought}
    covered, duplicate = set(), set()
    raw = 0
    for line in emitted(old_paths):
        raw += 1
        xy, rational, field = line.rstrip().split(b':')
        a,b = map(int,xy.split(b','))
        if (a,b) in targets:
            duplicate.add((a,b))
        parity = set()
        if both_sides:
            for token in rational.split(b','):
                if token:
                    p = int(token,16)
                    if p in primes:
                        parity.symmetric_difference_update((p<<30,))
        for token in field.split(b','):
            if token:
                p = int(token,16)
                if p in primes:
                    root = a*pow(b,-1,p)%p+1 if b%p else p+1
                    parity.symmetric_difference_update(((p<<30)|root,))
        covered.update(parity & sought)
    active = set(targets)-duplicate
    peeled = 0
    while active:
        freq = Counter(label for xy in active for label in targets[xy] if label not in covered)
        singles = {xy for xy in active if any(freq[label]==1 for label in targets[xy])}
        if not singles:
            break
        active -= singles
        peeled += len(singles)
    return dict(old_raw=raw,duplicates=len(duplicate),peeled=peeled,
                remaining=len(active))


def trial(lib, work, source, seed, case, prior=None):
    poly = source/'candidates/A.poly'
    polys,bad,_ = polys_for(lib,poly)
    miss = 1 if prior is None else 0
    normal = (48,51)
    widened = (52,54)
    lpb = (25,26)
    base = [lib/'sieve/las', '-poly',poly,'-fb1',source/'trial/default-A.fb',
            '-lim0',LIMITS[0],'-lim1',LIMITS[1],'-lpb0',25,'-lpb1',26,
            '-ncurves0',9,'-ncurves1',11,'-t',1,'-I',11,
            '-sqside',1,'-q0',700000,'-q1',701000]
    for arm in ('stock','wide'):
        caps = list(normal)
        screens = [1.90,1.93]
        if arm == 'wide':
            caps[miss] = widened[miss]
            screens[miss] = 2.15
        command = [*base,'-mfb0',caps[0],'-mfb1',caps[1],'-lambda0',screens[0],
                   '-lambda1',screens[1],'-out',work/arm]
        if arm == 'wide':
            command.extend(['-batch-print-survivors',work/'dump'])
        subprocess.run(list(map(str,command)),check=True,capture_output=True)
    counts = Counter()
    strict, other = {}, {}
    bins = Counter()
    obs = []
    for dump in sorted(work.glob('dump.*')):
        for line in dump.read_text().splitlines():
            if line.startswith('#'):
                q, root, side = map(int,HEADER.fullmatch(line).groups())
                assert 700000 <= q < 701000 and side == 1
                continue
            a,b,r,h = map(int,line.split())
            counts['dump_records'] += 1
            left = (r,h)
            if not (1 << normal[miss]) < left[miss] <= (1 << widened[miss]):
                continue
            partner = left[1-miss]
            known = partner == 1 or (partner < (1 << lpb[1-miss]) and fmpz(partner).is_prime())
            counts['band'] += 1
            counts['known_rational' if miss else 'known_algebraic'] += int(known)
            af = factors(h)
            rf = factors(r)
            residual_factors = (rf,af)[miss]
            bins[str(left[miss].bit_length())+'b'] += 1
            counts['below_algebraic_limit' if miss else 'below_rational_limit'] += int(min(residual_factors) < LIMITS[miss])
            algebraic_ok = all(p < (1 << 26) for p in af)
            rational_ok = all(p < (1 << 25) for p in rf)
            obs.append((q,root,a,b,r,h,bool(known),rf,af))
            assert (a-b*root) % q == 0
            norms = [abs(p.eval_h(a,b)) for p in polys]
            assert norms[0] % r == 0 and norms[1] % (q*h) == 0
            if not (algebraic_ok and rational_ok and gcd(a,b)==1):
                continue
            if min(residual_factors) >= LIMITS[miss]:
                assert len(residual_factors) == 2 and min(residual_factors) > (1 << (normal[miss]-lpb[miss]))
            line = relation((a,b),[factors(v) for v in norms])
            point, _ = labels(line.encode(),bad,polys)
            for field,limit in zip(line.split(':')[1:],(1<<25,1<<26)):
                assert all(int(t,16)<limit for t in field.strip().split(',') if t)
            (strict if known else other)[point] = line
    assert counts['dump_records'] == int(re.search(r'^# Total (\d+) reports',(work/'wide').read_text(),re.M)[1])
    before = {labels(line,bad)[0] for line in emitted([seed,work/'stock'])}
    def fresh(mapping, file, seen):
        rows = {p:line for p,line in mapping.items() if p not in seen}
        file.write_text(''.join(rows[p] for p in sorted(rows)))
        return len(rows)
    counts['new_strict_rows'] = fresh(strict,work/'strict',before)
    counts['new_other_rows'] = fresh(other,work/'other',before | strict.keys())
    counts['stock_rows'] = sum(1 for _ in emitted([work/'stock']))
    extra = [line for d in (strict,other) for p,line in sorted(d.items()) if p not in before]
    archives = sorted((source/'trial').glob('ordinary-default-A-*.rels'))
    assert archives
    added = [work/'strict',work/'other']
    if prior is not None:
        assert prior['poly'] == poly.read_text() and prior['counts']['stock_rows'] == counts['stock_rows']
        earlier = [line+'\n' for line in prior['strict_rows']+prior['other_rows']]
        (work/'opposite').write_text(''.join(earlier))
        added.append(work/'opposite')
        extra += earlier
    enlarged = missing_partners(extra,[seed, work/'stock', *archives],bad,both_sides=prior is not None)
    if enlarged['remaining']:
        rows = Rows(bad, limits=LIMITS)
        higher = []
        rows.ingest([seed, work/'stock', *archives],higher_rows=higher)
        old_rank_deficit = all_nullity(rows,higher)
        rows.ingest(added,higher_rows=higher)
        enlarged['new_cancellations'] = all_nullity(rows,higher) - old_rank_deficit
    else:
        enlarged['new_cancellations'] = 0
    filter_results = {}
    for name, extras in [('ordinary',[]),('augmented',added)]:
        dest = work/name
        dest.mkdir()
        src = dest/'input.rels'
        with src.open('wb') as out:
            raw = 0
            for line in emitted([seed,work/'stock',*archives,*extras]):
                out.write(line)
                raw += 1
        filter_results[name] = native(lib,source,name,'A',src,raw,lpb=(25,26))
    # Graph ignores ambiguous bad ideals under the same convention in every arm.
    metrics = []
    graphs = [[seed],[seed,work/'stock'],[seed,work/'stock',work/'strict'],
              [seed,work/'stock',work/'strict',work/'other']]
    if prior is not None:
        graphs.append([seed,work/'stock',*added])
    for paths in graphs:
        rows = Rows(bad,limits=LIMITS)
        higher = []
        rows.ingest(paths,higher_rows=higher)
        metrics.append(dict(unique=len(rows.seen),nullity=all_nullity(rows,higher)))
    return dict(case=case,counts=dict(counts),band_by_bits=dict(bins),archive=enlarged,
                archive_filter=filter_results,
                archived_files=[f.name for f in archives],poly=poly.read_text(),
                strict_rows=[line.strip() for p,line in sorted(strict.items()) if p not in before],
                other_rows=[line.strip() for p,line in sorted(other.items()) if p not in before and p not in strict],
                ordered_graphs=metrics,labels_sha256=sha256(json.dumps(sorted(obs)).encode()).hexdigest())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('lib','polynomial_root','seed_root'):
        parser.add_argument(key,type=Path)
    parser.add_argument('--mirror-of',type=Path,help='Algebraic census JSONL. Rescue the rational side and test the union.')
    args = parser.parse_args()
    earlier = {} if args.mirror_of is None else {d['case']:d for d in map(json.loads,args.mirror_of.read_text().splitlines())}
    for i in range(1,5):
        case = f'c100-{i}'
        with tempfile.TemporaryDirectory() as tmp:
            print(json.dumps(trial(args.lib,Path(tmp),args.polynomial_root/case,
                                   args.seed_root/case/'seed.rels',case,
                                   earlier[case] if args.mirror_of else None)),flush=True)
