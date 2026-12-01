"""Build matched rational representatives of the four tied Edwards families.

Usage: python isogenies.py GALDATA.sage /path/to/gp > four_curves.txt
Reads the published polynomials as data, then verifies rational curve
isomorphisms and the transported rational points with PARI/GP.
"""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt
import re
import subprocess
import sys

LABELS = ('X189d','X192i','X207n','X211m')


def sqrtq(z):
    if z<0:
        return None
    a,b = isqrt(z.numerator),isqrt(z.denominator)
    return F(a,b) if a*a==z.numerator and b*b==z.denominator else None


def orbit(e,ex,ey):
    a,d = -1,-e**4
    A,B = 2*(a+d)/(a-d),4/(a-d)
    u = (1+ey)/(1-ey)
    queue = [(A*B,B**2,B*u,B**2*u/ex,1)]
    seen = set()
    for h,b,x,y,degree in queue:
        assert y*y==x*(x*x+h*x+b)
        ca,cb = b-h*h/3, 2*h**3/27-h*b/3
        j = 1728*(4*ca**3)/(4*ca**3+27*cb**2)
        if j in seen:
            continue
        seen.add(j)
        roots = [F(0)]
        delta = sqrtq(h*h-4*b)
        if delta is not None:
            roots.extend([(-h+delta)/2,(-h-delta)/2])
        mont = None
        for r in roots:
            t, ar, br = x-r, h+3*r, b+2*h*r+3*r*r
            assert t and y*y==t*(t*t+ar*t+br)
            sq = sqrtq(br)
            if sq and mont is None:
                ma,mx = ar/sq,t/sq
                assert mx**3+ma*mx**2+mx==y*y/sq**3
                mont = ma,mx
            # Quotient by the rational point (r,0), transporting the point.
            queue.append((-2*ar,ar*ar-4*br,t+ar+br/t,y*(1-br/t**2),2*degree))
        if mont is not None:
            yield ca,cb,j,*mont,degree


def build(data,gp):
    raw = data.read_text()
    functions = []
    for name in LABELS:
        record = raw[raw.index("['"+name+"',"):]
        polynomials = re.match(r"\['[^']+', \d+, \[\[.*?\]\], \[([-0-9t ^*+]+), ([-0-9t ^*+]+)\]\]",record)
        assert polynomials is not None
        functions.append("["+polynomials[1]+","+polynomials[2]+"]")
    code = "families=["+",".join(functions)+"];\n"
    code += r"""
match(g,ca,cb,j,ma,mx,degree)={
  for(k=1,4,
    my(aa=families[k][1],bb=families[k][2],poly=(j-1728)*4*aa^3+j*27*bb^2);
    my(roots=polrootspadic(poly,1009,12));
    for(jj=1,#roots,
      my(v=bestappr(roots[jj]),av=subst(aa,t,v),bv=subst(bb,t,v),w);
      if(!av||!bv||!issquare(cb*av/(ca*bv),&w),next);
      if(ca==w^4*av&&cb==w^6*bv,
        print(k," ",g," ",ma," ",mx," ",degree," ",v);break)));
}
"""
    for l in Path(__file__).with_name("edwards_points.txt").read_text().splitlines():
        g,e,ex,ey = map(F,l.split())
        for c in orbit(e,ex,ey):
            code+="match("+",".join(map(str,(g,*c)))+");\n"
    result = subprocess.run([str(gp),"-s","256M","-q","-f"],input=code,
                            text=True,capture_output=True,check=True)
    if result.stderr:
        raise RuntimeError(result.stderr[-3000:]+" produced lines "+str(len(result.stdout.splitlines())))
    seen = {}
    for row in result.stdout.splitlines():
        k,g,*_ = row.split()
        seen.setdefault((k,g),row)
    if len(seen)!=48:
        raise RuntimeError(f"Expected 48 distinctly labelled representatives, got {len(seen)}: {list(seen)}")
    print("\n".join(seen.values()))


if __name__=="__main__":
    build(*map(Path,sys.argv[1:]))
