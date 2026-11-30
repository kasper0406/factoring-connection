"""Run the frozen comparison in equation-pair-plan.md. No factor enters a generator."""

import argparse
from collections import defaultdict
from hashlib import sha256
from itertools import cycle
import json
from math import gcd, isqrt, prod

from gmpy2 import is_prime, jacobi


MULTIPLIERS = (1, 3, 5, 7, 11, 13, 17, 19)
PRIMES = [p for p in range(2, 402) if is_prime(p)]
PROBES = [(p, {j*j % p for j in range(1, p)}) for p in PRIMES[1:15]]
ARMS = ('near', 'near_multi', 'cf', 'cf_multi', 'cf_neighbors')


def make_instance(bits, index):
    primes = []
    for side in range(2):
        h = sha256(f'cross-equation-split-v1/{bits}/{index}/{side}'.encode()).digest()
        span = 1 << (bits//2-2)
        start = 3*span + int.from_bytes(h, 'big') % span
        residue = 3 + 4*((index >> side) & 1)
        p = start + (residue-start) % 8
        while not is_prime(p) or p in primes:
            p += 8
        primes.append(p)
    n = prod(primes)
    assert n.bit_length() == bits
    return n


def near(n, k):
    target = k*n
    mid = isqrt(target)
    step = 0
    while True:
        for x in (mid-step, mid+1+step):
            yield x % (2*n), x*x-target, 1, k
        step += 1


def convergents(n, k, neighbors=False):
    target = k*n
    root = isqrt(target)
    p, q, a = 0, 1, root
    prev2_x, prev_x, prev2_y, prev_y = 0, 1, 1, 0
    last_norm = 1
    sign = 1
    while True:
        x = (a*prev_x+prev2_x) % (2*n)
        y = (a*prev_y+prev2_y) % 2
        p = a*q-p
        q = (target-p*p)//q
        norm = -sign*q
        yield x, norm, y, k
        if neighbors:
            cross = sign*p
            for c in (1, -1):
                yield (x+c*prev_x) % (2*n), norm+last_norm+2*c*cross, (y+c*prev_y)%2, k
        a = (root+p)//q
        prev2_x, prev_x, prev2_y, prev_y = prev_x, x, prev_y, y
        last_norm = norm
        sign = -sign


def candidates(n, arm):
    menu = MULTIPLIERS if arm.endswith('multi') else (1,)
    generators = [near(n,k) if arm.startswith('near') else convergents(n,k,arm=='cf_neighbors')
                  for k in menu]
    for generator in cycle(generators):
        yield next(generator)


def square_class_key(y):
    z = abs(y)
    key = int(y < 0)
    for p, residues in PROBES:
        unit = z
        odd = 0
        while unit % p == 0:
            unit //= p
            odd ^= 1
        key = (key << 2) | (odd << 1) | int(unit % p in residues)
    return key


def smooth_word(y):
    z = abs(y)
    bits = int(y < 0)
    for i,p in enumerate(PRIMES,1):
        while z % p == 0:
            bits ^= 1 << i
            z //= p
        if z == 1:
            return bits
    return None


def check_root(n, x, y):
    assert (x*x-y*y) % n == 0 and gcd(x*y,n) == 1
    d = gcd(x-y,n)
    return d if 1 < d < n else None


def trial(n, arm, budget):
    pool = defaultdict(list)
    seen = set()
    basis = {}
    smooth = []
    result = dict(n=n, arm=arm, budget=budget, duplicate=0, first_pair=None, first_matrix=None,
                  first_square=None, first_incidental=None, local_matches=0, equal_cores=0)
    for i,(x,y,bpar,k) in enumerate(candidates(n,arm),1):
        if i > budget:
            break
        assert y and (x*x-y)%n == 0
        common = gcd(x,n)
        if common > 1:
            if common < n and result['first_incidental'] is None:
                result['first_incidental'] = [i, common]
            continue
        once = min(x%n, (-x)%n), y
        if once in seen:
            result['duplicate'] += 1
            continue
        seen.add(once)
        z = isqrt(abs(y))
        if z*z == abs(y):
            if y > 0 and result['first_square'] is None:
                d = check_root(n,x,z)
                if d:
                    result['first_square'] = [i,d]
        elif result['first_pair'] is None:
            tag = None
            if k == 1:
                tag = int(jacobi(x,n)) * (-1 if n%8 == 5 and (x%2)*bpar else 1)
            record = (i,x,y,bpar,k,tag)
            group = pool[square_class_key(y)]
            for prior in group:
                result['local_matches'] += 1
                square = prior[2]*y
                root = isqrt(square)
                if root*root != square:
                    continue
                result['equal_cores'] += 1
                factor = check_root(n,prior[1]*x,root)
                if prior[5] is not None and tag is not None:
                    assert bool(factor) == (prior[5] != tag)
                if factor:
                    result['first_pair'] = dict(at=i, factor=factor, root=root%n,
                                                earlier=prior, later=record)
                break
            else:
                group.append(record)
        if result['first_matrix'] is not None:
            continue
        word = smooth_word(y)
        if word is None:
            continue
        trace = 1 << len(smooth)
        smooth.append((x,y))
        while word and word.bit_length() in basis:
            v,t = basis[word.bit_length()]
            word ^= v
            trace ^= t
        if word:
            basis[word.bit_length()] = word,trace
        else:
            chosen = [r for j,r in enumerate(smooth) if trace >> j & 1]
            product = prod(r[1] for r in chosen)
            root = isqrt(product)
            assert root*root == product
            d = check_root(n,prod(r[0] for r in chosen),root)
            if d:
                result['first_matrix'] = [i,d,len(chosen)]
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--instances',type=int,default=12)
    parser.add_argument('--budget',type=int,default=8192)
    parser.add_argument('--bits',type=int,nargs='+',default=(40,52))
    args=parser.parse_args()
    for bits in args.bits:
        for idx in range(args.instances):
            n = make_instance(bits,idx)
            for arm in ARMS:
                print(json.dumps(dict(bits=bits,index=idx,**trial(n,arm,args.budget))),flush=True)
