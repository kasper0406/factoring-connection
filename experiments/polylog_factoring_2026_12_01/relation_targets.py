"""Build search targets and retain witnesses from an NFS large-ideal graph."""
from collections import Counter, defaultdict, deque
from itertools import combinations
import json
from math import sqrt
from pathlib import Path
import sys

PREVIOUS = Path(__file__).resolve().parents[1]/'polylog_factoring_2026_11_30'
sys.path.insert(0,str(PREVIOUS))
from rsa120_rows import Graph
from flint import fmpz_poly

LIMITS = (650000,800000)
MASK = (1<<30)-1


def polys_for(lib, path):
    sys.path.insert(0,str(lib/'scripts'))
    from cadofactor.cadotask import Polynomials
    obj=Polynomials(path.read_text().splitlines())
    g,f=[obj.get_polynomial(i) for i in (0,1)]
    return (g,f),abs(int(fmpz_poly(list(f)).discriminant())*f[-1]*g[-1]),float(obj.skew)


def emitted(paths):
    for path in paths:
        with path.open('rb') as f:
            for line in f:
                if line.endswith(b'\n') and line.strip() and not line.startswith(b'#'):
                    yield line


def labels(line, bad, polys=None):
    point,*sides=line.strip().split(b':')
    a,b=map(int,point.split(b','))
    parity=set()
    ambiguous=False
    for side,field in enumerate(sides):
        n=1
        for tok in field.split(b','):
            if not tok: continue
            p=int(tok,16)
            if polys is not None: n*=p
            if p<=LIMITS[side]: continue
            ambiguous |= bad%p==0
            root=0 if side==0 else (a*pow(b,-1,p)%p+1 if b%p else p+1)
            parity.symmetric_difference_update(((p<<30)|root,))
        if polys is not None: assert n==abs(polys[side].eval_h(a,b))
    return (a,b),None if ambiguous else tuple(sorted(parity))


class State:
    def __init__(self,bad,paths,polys=None):
        self.seen=set()
        self.graph=Graph()
        self.adj=defaultdict(dict)
        self.touch=Counter()
        self.degree=Counter()
        self.usable=0
        for line in emitted(paths):
            point,vec=labels(line,bad,polys)
            if point in self.seen: continue
            self.seen.add(point)
            if vec is None: continue
            self.touch.update(vec)
            if not vec:
                self.usable+=1
            elif len(vec)<=2:
                x=vec[0]
                y=vec[1] if len(vec)==2 else 0
                self.usable+=self.graph.add_edge(x,y)
                self.degree.update(vec)
                self.adj[x].setdefault(y,point)
                self.adj[y].setdefault(x,point)
        self.ground=self.graph.root(0)
        self.depth={0:0}
        queue=deque([0])
        while queue:
            x=queue.popleft()
            for y in self.adj[x]:
                if y not in self.depth:
                    self.depth[y]=self.depth[x]+1
                    queue.append(y)

    def path(self,x,y):
        queue=deque([x]); parent={x:None}
        while queue and y not in parent:
            here=queue.popleft()
            for node in self.adj[here]:
                if node not in parent:
                    parent[node]=here
                    queue.append(node)
        out=[]
        while y!=x:
            prev=parent[y]
            out.append(self.adj[prev][y])
            y=prev
        return list(reversed(out))


def shortest_shape(q,r,skew):
    # Gauss reduction in a determinant-one skew transform, normalized by sqrt(q).
    k=sqrt(skew)
    u,v=(q/k,0.),(r/k,k)
    for _ in range(70):
        nu=u[0]*u[0]+u[1]*u[1]; nv=v[0]*v[0]+v[1]*v[1]
        if nu>nv:
            u,v=v,u; nu=nv
        m=round((u[0]*v[0]+u[1]*v[1])/nu)
        if m==0: return sqrt(nu/q)
        v=v[0]-m*u[0],v[1]-m*u[1]
    raise ArithmeticError('skew reduction failed')


def catalog(state,g,skew,used):
    actions=[]
    eligible={}
    for x in sorted(k for k in state.adj if k):
        p, tag=x>>30,x&MASK
        side=int(tag!=0)
        if tag>p: continue
        r=tag-1 if side else -int(g[0])*pow(int(g[1]),-1,p)%p
        eligible[x]=(side,p,r)
        if (side,p,r) in used: continue
        leader=state.graph.root(x)
        kind='ground' if x in state.depth else 'open'
        actions.append(dict(kind=kind,side=side,q=p,r=r,degree=state.degree[x],
                            touch=state.touch[x],size=-state.graph.parent[leader],
                            depth=state.depth.get(x,0),shape=shortest_shape(p,r,skew),
                            nodes=(x,),point=next(iter(state.adj[x].values()))))
    pairs=set()
    for mid,near in state.adj.items():
        if mid in state.depth: continue
        for x,y in combinations(sorted(k for k in near if k in eligible),2):
            if (x,y) in pairs or y in state.adj[x]: continue
            s,p,r=eligible[x]; t,q,v=eligible[y]
            if s!=t or p==q: continue
            pairs.add((x,y))
            mod=p*q; root=r+p*((v-r)*pow(p,-1,q)%q)
            if (s,mod,root) in used: continue
            leader=state.graph.root(mid)
            actions.append(dict(kind='chord',side=s,q=mod,r=root,degree=min(state.degree[x],state.degree[y]),
                                touch=min(state.touch[x],state.touch[y]),size=-state.graph.parent[leader],depth=2,
                                shape=shortest_shape(mod,root,skew),nodes=(x,y),point=state.adj[mid][x],
                                other_point=state.adj[mid][y],middle=mid))
    return actions
