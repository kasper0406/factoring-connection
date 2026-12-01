"""Check equal-budget trial certificates and summarize paired input timings."""

import argparse
from collections import Counter
import json
from math import isclose
from pathlib import Path
from random import Random
from statistics import geometric_mean, mean, median


def summarize(path):
    rows = [json.loads(line) for line in path.read_text().splitlines()]
    cases = {(r['bits'],r['index'],r['arm']):r for r in rows}
    assert len(cases) == len(rows) and len({r['cohort'] for r in rows}) == 1
    arms = sorted({r['arm'] for r in rows})
    sizes = sorted({r['bits'] for r in rows})
    inputs = sorted({(r['bits'],r['index']) for r in rows})
    cohort = rows[0]['cohort']
    expected_arms = {
        'equal-budget-v1': {'fixed','fixed8','open1000','open961','ordinary4','signed4','signed8'},
        'equal-budget-mixed-v1': {'fixed','open1000','open961','mixed','mixed-sign','signed4'},
    }
    assert set(arms) == expected_arms[cohort]
    assert inputs == [(b,i) for b in (96,104) for i in range(6)]
    assert set(cases) == {(b,i,a) for b,i in inputs for a in arms}
    numbers = set()
    for b,i in inputs:
        group = [cases[b,i,a] for a in arms]
        assert len({r['n'] for r in group}) == 1 and group[0]['n'] not in numbers
        numbers.add(group[0]['n'])
        for r in group:
            n,m,coeff = r['n'],r['m'],r['coeff']
            factor = r['factor']
            assert n.bit_length() == b and 1 < factor < n and n%factor == 0
            assert sum(c*m**j for j,c in enumerate(coeff)) == n
            assert isclose(r['total_s'],sum(r[k] for k in ('setup_s','sieve_s','failed_probes_s',
                             'filter_s','block_wiedemann_s','characters_sqrt_s')))
            assert 0 <= r['search_s'] <= r['setup_s']
            if 'scores' in r:
                assert len(r['scores']) == 20 and r['scores'][r['winner']] == max(r['scores'])
            if r['arm'] in ('fixed8','signed8','signed4','ordinary4'):
                d = 4 if r['arm'] in ('signed4','ordinary4') else 8
                assert (3*coeff[3]*m+coeff[2])%d == 0
                assert (3*coeff[3]*m*m+2*coeff[2]*m+coeff[1])%d == 0
            if r['arm'] in ('mixed','mixed-sign'):
                u,v = -(3*coeff[3]*m+coeff[2]),3*coeff[3]*m*m+2*coeff[2]*m+coeff[1]
                assert u%2 == 0 and u%4 == v%4
            if r['arm'] in ('signed4','signed8','fixed8','mixed-sign'):
                assert r['inspected'] == r['sqrt_attempts'] + r['skipped']
        for plain, guided in (('ordinary4','signed4'),('mixed','mixed-sign')):
            if plain not in arms:
                continue
            ordinary,signed = cases[b,i,plain],cases[b,i,guided]
            for k in ('m','coeff','skew','winner','scores','raw','batches','matrix_rows',
                      'matrix_cols','sparse_nonzeros','dependencies'):
                assert ordinary[k] == signed[k]
            assert ordinary['sqrt_attempts'] == signed['inspected']
    print(path.name,len(rows),'runs;',len(inputs),'inputs')
    for a in arms:
        rr = [cases[b,i,a] for b,i in inputs]
        print(a,dict(mean_s=mean(r['total_s'] for r in rr), batches=mean(r['batches'] for r in rr),
                     search_s=mean(r['search_s'] for r in rr),roots=sum(r['sqrt_attempts'] for r in rr)))
    for a,b in [('open1000','signed4'),('open961','signed4'),('fixed','signed4'),
                ('signed8','signed4'),('ordinary4','signed4'),('fixed8','signed4'),
                ('fixed8','signed8'),('fixed','open1000'),('open1000','open961'),
                ('open1000','mixed-sign'),('open961','mixed-sign'),('signed4','mixed-sign'),
                ('mixed','mixed-sign'),('fixed','mixed-sign')]:
        if a not in arms or b not in arms:
            continue
        groups = [[cases[k,i,a]['total_s']/cases[k,i,b]['total_s'] for k,i in inputs if k==size]
                  for size in sizes]
        ratios = [x for group in groups for x in group]
        rng = Random(7841)
        draws = sorted(geometric_mean(x for group in groups for x in rng.choices(group,k=len(group)))
                       for j in range(10000))
        print(a,'/',b, dict(wins=sum(x>1 for x in ratios), geometric=geometric_mean(ratios),
                              median=median(ratios), interval=[draws[249],draws[9749]]))
    for arm in ('signed4','mixed-sign'):
        if arm not in arms:
            continue
        counts = Counter()
        for b,i in inputs:
            r=cases[b,i,arm]
            m,(c0,c1,c2,L)=r['m'],r['coeff']
            counts[-(3*L*m+c2)%8,(3*L*m*m+2*c2*m+c1)%8]+=1
        print(arm,'selected modulo-eight classes',dict(counts))
    return numbers


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('paths',type=Path,nargs='+')
    seen=set()
    for path in parser.parse_args().paths:
        fresh=summarize(path)
        assert seen.isdisjoint(fresh)
        seen.update(fresh)
