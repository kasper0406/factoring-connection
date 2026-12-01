"""Measure the marginal return of a side worker against an unchanged primary sieve."""
import argparse
from pathlib import Path

from audit_relation_search import full
from relation_targets import polys_for
from run_relation_search import headers, jobs, read, write


def compare(lib, old, work):
    results = []
    for i in range(1, 5):
        name = f'c100-{i}'
        case = work/name
        _, bad, _ = polys_for(lib, old/name/'candidates/A.poly')
        seed = [case/'seed.rels']
        main = jobs(case, 1, 'ordinary', True)
        target = jobs(case, 1, 'model', True)
        ordinary = jobs(case, 2, 'ordinary', True)
        assert len(main) == len(target) == len(ordinary) == 1
        q1 = headers(main)
        q2 = headers(ordinary)
        assert max(q for _, q, _ in q1) < min(q for _, q, _ in q2)
        paths = {'seed': seed, 'main': seed+main, 'target_alone': seed+target,
                 'ordinary_alone': seed+ordinary, 'main_and_target': seed+main+target,
                 'both_ordinary': seed+main+ordinary}
        counts = {}
        for label, files in paths.items():
            graph, all_rows, unique, _ = full(files, bad)
            counts[label] = dict(primary=graph, all_rows=all_rows, unique=unique)
        for label, arm in (('main','ordinary'),('target_alone','model')):
            archived = read(case/'r1/equal'/f'{arm}.audit.json')
            assert counts[label]['primary']-counts['seed']['primary'] == archived['primary']
            assert counts[label]['all_rows']-counts['seed']['all_rows'] == archived['all_increment']
        cpu = {}
        for label, epoch, arm in (('main',1,'ordinary'),('target',1,'model'),('second_ordinary',2,'ordinary')):
            timings = read(case/f'r{epoch}/equal'/f'{arm}.time.json')
            cpu[label] = sum(t['native_cpu'] for t in timings['operations'])
        results.append(dict(case=name,counts=counts,native_cpu=cpu,
                            ordinary_q_ranges=[[min(q for _,q,_ in h),max(q for _,q,_ in h)] for h in (q1,q2)]))
    sums = {}
    for metric in ('primary','all_rows'):
        sums[metric] = {label:sum(r['counts'][label][metric]-r['counts']['seed'][metric] for r in results)
                        for label in ('main','target_alone','ordinary_alone','main_and_target','both_ordinary')}
    return dict(cases=results,total_increment=sums)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ('lib','old','work','output'):
        parser.add_argument(argument,type=Path)
    args = parser.parse_args()
    result = compare(args.lib,args.old,args.work)
    write(args.output,result)
    print(result['total_increment'])
