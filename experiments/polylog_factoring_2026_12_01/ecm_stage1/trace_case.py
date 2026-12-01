"""Locate the first undefined projective pair for the recorded exceptional case."""
import json
from pathlib import Path
import sys

from measure import prime_answer


def trace(tape, p, A, x):
    b=(A+2)*pow(4,-1,p)%p
    points=[(x%p,1)]
    coeffs=[1]
    ops=iter(tape.read_bytes())
    for i,(left,right,diff) in enumerate(zip(ops,ops,ops),start=1):
        u,v=points[-1-left]
        w,z=points[-1-right]
        a,c=coeffs[-1-left],coeffs[-1-right]
        if diff==255:
            m,n=(u+v)**2%p,(u-v)**2%p
            out=m*n%p,(m-n)*(n+b*(m-n))%p
        else:
            dx,dz=points[-1-diff]
            out=4*dz*(u*w-v*z)**2%p,4*dx*(u*z-w*v)**2%p
        if out==(0,0):
            assert diff!=255 and abs(a-c)==coeffs[-1-diff]
            return dict(step=i,difference=points[-1-diff],
                        affine_difference_x=prime_answer(p,A,x,abs(a-c)),
                        affine_sum_x=prime_answer(p,A,x,a+c))
        points.append(out)
        coeffs.append(a+c)
    raise AssertionError('No undefined pair')


if __name__=='__main__':
    root=Path(sys.argv[1])
    records=json.loads(Path(sys.argv[2]).read_text())
    case=next(c for c in records if c['kind']=='small' and c['case']==29)
    p,A,x=[int(case[k]) for k in ('p','A','x')]
    result={name:trace(root/f"700-{name}.bin",p,A,x) for name in ('flat','packed')}
    print(json.dumps(result,indent=2))
