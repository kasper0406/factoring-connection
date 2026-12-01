"""Recheck saved choices and divisors using the separately generated factors."""
import csv
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import fmpz
from confirm import decide
from curves import catalogue
from policy import fit
from tied import panel, DOMAIN
from trial import inputs, index, symbol, Engine


def verify(results):
    unique_cases=set()
    all_primes=set()
    hit_total=0
    root=results/'raw'
    for prefix,domain,curves in (('','public-ecm-choice-v1',catalogue()),('tied-',DOMAIN,panel()[1])):
        frozen=json.loads((results/(prefix+'frozen.json')).read_text())
        engine=object.__new__(Engine)
        engine.catalogue=curves
        used=set()
        for phase in ('train','validation','test'):
            truth={n:(p,q) for n,p,q in inputs(phase,domain=domain)}
            primes={p for pair in truth.values() for p in pair}
            assert len(primes)==2*len(truth) and primes.isdisjoint(used)
            used|=primes
            assert set(truth).isdisjoint(unique_cases)
            unique_cases.update(truth)
            mask={}
            with gzip.open(root/(prefix+phase+'.csv.gz'),'rt') as fp:
                for row in csv.DictReader(fp):
                    n=int(row['n'])
                    p,q=truth[n]
                    a,i=int(row['arm']),int(row['curve'])
                    f=int(row['factor'])
                    assert f in (1,p,q,n) and n%f==0 and i==index(n)
                    method=row.get('method',str(a))
                    old=mask.setdefault(n,{})
                    assert method not in old
                    old[method]=(a,f)
                    if phase=='test':
                        assert a==decide(method,n,i,engine,frozen)
                    else:
                        assert int(row['jacobi'])==symbol(curves[a][i],n)
                        assert (int(row['p']),int(row['q']))==(p,q)
                    hit_total+=int(1<f<n)
            assert set(mask)==set(truth)
            assert all(len(v)==(8 if phase=='test' else 4) for v in mask.values())
            if phase=='test':
                for v in mask.values():
                    assert all((a,f)==v['arm'+str(a)] for a,f in v.values())
        all_primes.update(used)
        with TemporaryDirectory() as d:
            paths=[]
            for phase in ('train','validation'):
                p=Path(d)/phase
                p.write_bytes(gzip.decompress((root/(prefix+phase+'.csv.gz')).read_bytes()))
                paths.append(p)
            locked=Path(d)/'frozen.json'
            fit(*paths,locked)
            assert json.loads(locked.read_text())==frozen
    truth={n:(p,q) for n,p,q in inputs('test',count=1000,domain='matched-isogeny-control-v1')}
    assert set(truth).isdisjoint(unique_cases)
    with gzip.open(root/'matched.csv.gz','rt') as fp:
        checked=set()
        for row in csv.reader(fp):
            if row[0]=='n': continue
            n,i,*factors=map(int,row)
            p,q=truth[n]
            assert i==index(n) and n not in checked
            assert len(factors)==4 and all(f in (1,p,q,n) and n%f==0 for f in factors)
            checked.add(n)
            all_primes.update((p,q))
    assert checked==set(truth)
    assert all(fmpz(p).is_prime() for p in all_primes)
    print(f"Verified {len(unique_cases)+len(truth)} distinct design and test moduli, both frozen rules, "
          f"{len(all_primes)} prime values and {hit_total} proper-factor records across the two policy tables.")


if __name__=='__main__':
    verify(Path(__file__).with_name('results'))
