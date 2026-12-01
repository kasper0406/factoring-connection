"""Audit stored certificates, cross-check the two workers, and summarize paired results."""
from collections import Counter
import json
from math import prod
from pathlib import Path
from statistics import median

from flint import fmpz

RAW = Path(__file__).resolve().parents[1]/'raw'/'smoothenum'


def read(name):
    return [json.loads(line) for line in (RAW/f'near_miss_{name}.jsonl').read_text().splitlines()]


def split(row):
    assert 1 < row['factor'] < row['n'] and row['n'] % row['factor'] == 0


def main():
    training = read('census')
    assert sorted(r['bits'] for r in training) == [100,110,118]
    for d in training:
        split(d['stock'])
        split(d['oracle'])
        assert d['oracle']['n'] == d['stock']['n']
        assert sum(x['seen'] for x in d['bins'].values()) == d['counts']['in_band']
        assert sum(x['accepted'] for x in d['bins'].values()) == d['counts']['accepted_records']
    print('Development',[(r['bits'],r['stock']['batches'],r['oracle']['batches']) for r in training])
    print('Development counts',sum((Counter(r['counts']) for r in training), Counter()),
          'new coordinates',sum(sum(r['extra_per_batch']) for r in training))

    times = read('timings')
    buckets = {(r['mode'],r['bits'],r['index'],r['arm']): r for r in times}
    assert len(times)==len(buckets)==72
    assert len({r['n'] for r in times}) == 9
    assert not {r['n'] for r in times} & {r['stock']['n'] for r in training}
    for r in times:
        split(r)
        key = (r['bits'],r['index'],r['arm'])
        x,y = (buckets[(mode,*key)] for mode in ('restarted','stream'))
        assert (x['n'],x['raw'],x['batches']) == (y['n'],y['raw'],y['batches'])
    for mode in ('restarted','stream'):
        for arm in ('stock','size','wide','fixed-screen'):
            pairs = [(r,buckets[m,b,i,'stock']) for (m,b,i,a),r in buckets.items() if m==mode and a==arm]
            field = 'observed_elapsed_s' if mode=='stream' else 'total_s'
            ratios = [r[field]/s[field] for r,s in pairs]
            print(mode,arm,len(pairs),'batches',sum(r['batches'] for r,_ in pairs),
                  'fewer',sum(r['batches']<s['batches'] for r,s in pairs),
                  'faster',sum(x<1 for x in ratios),'median time ratio',round(median(ratios),3))

    ranked = read('ranked')
    seen = {r['n'] for r in times} | {r['stock']['n'] for r in training}
    assert len(ranked) == len({r['stock']['n'] for r in ranked} - seen) == 6
    for d in ranked:
        split(d['stock'])
        split(d['oracle'])
        small, llm = (d['ranked'][k] for k in ('smallest','smooth-partner'))
        assert small['selected'] == llm['selected']
        for arm in (small,llm):
            split(arm['native'])
            assert arm['native']['n'] == d['stock']['n']
            assert all(a <= b for a,b in zip(arm['additions'],arm['selected'],strict=True))
    for arm in ('smallest','smooth-partner'):
        runs = [d['ranked'][arm] for d in ranked]
        print('Equal quota',arm,'selected',sum(sum(r['selected']) for r in runs),
              'extra',sum(sum(r['additions']) for r in runs),
              'batches',sum(r['native']['batches'] for r in runs))

    prime_cache = {}
    original = {r['case']:r for r in read('c100')}
    for name in ('c100','mirror'):
        rows = read(name)
        assert len({r['case'] for r in rows})==len(rows)==4
        counts = Counter()
        for d in rows:
            counts.update(d['counts'])
            coeff = {}
            for line in d['poly'].splitlines():
                if ':' in line and not line.startswith('#'):
                    key,value = line.split(':',1)
                    if key.startswith(('Y','c')):
                        coeff[key] = int(value)
            polys = [[coeff['Y0'],coeff['Y1']],[coeff[f'c{i}'] for i in range(len(coeff)-2)]]
            points = set()
            for tag in ('strict','other'):
                assert len(d[tag+'_rows']) == d['counts']['new_'+tag+'_rows']
                for row in d[tag+'_rows']:
                    xy,*sides = row.split(':')
                    assert xy not in points
                    points.add(xy)
                    a,b = map(int,xy.split(','))
                    for side,(field,poly) in enumerate(zip(sides,polys,strict=True)):
                        pf = [int(t,16) for t in field.split(',') if t]
                        for p in pf:
                            if p not in prime_cache:
                                prime_cache[p] = fmpz(p).is_prime()
                            assert prime_cache[p] and p < 1<<(25+side)
                        norm = sum(c*a**j*b**(len(poly)-1-j) for j,c in enumerate(poly))
                        assert prod(pf) == abs(norm)
            before,after = d['archive_filter']['ordinary'],d['archive_filter']['augmented']
            assert not before['ready'] and not after['ready']
            union = set(points)
            if name == 'mirror':
                primary = original[d['case']]
                union.update(line.split(':')[0] for name in ('strict_rows','other_rows') for line in primary[name])
            archive = d['archive']
            assert len(union) == sum(archive[key] for key in ('duplicates','peeled','remaining'))
            assert 0 <= archive['new_cancellations'] <= archive['remaining']
            assert d['ordered_graphs'][-1]['nullity'] == d['ordered_graphs'][1]['nullity']
            print(name,d['case'],'new rows',len(points),'archive',d['archive'],
                  'native excess',before['excess'],after['excess'])
        print(name,dict(counts))


if __name__ == '__main__':
    main()
