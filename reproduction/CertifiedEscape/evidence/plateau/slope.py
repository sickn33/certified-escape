"""Rigorous compact-mass secant minus dry tangent on the entire outward
reference arc. Derivatives are partials at n=1, not along the flight."""
from fractions import Fraction as Q
import hashlib,sys,json
from pathlib import Path
from flint import arb as A,ctx
if not __debug__:raise RuntimeError('Assertions required')
ctx.prec=144
def exact(q):
    return A(q.numerator)/q.denominator
def hull(row):
    return exact(min(row)).union(exact(max(row)))
def load(net):
    pars=[A(float(w)) for w in Path(net+'.net').read_text().split()]
    assert len(pars)==217 and all(p.is_exact() for p in pars)
    a=pars[:36];u=pars[36:48];v=pars[48:192];t=pars[192:204];g=pars[204:216]
    rows=list(zip(a[::3],a[1::3],a[2::3],u))
    lines=[v[12*i:12*i+12] for i in range(12)]
    hg=A(json.load(open('best.json'))['span'])
    assert hg.is_exact() and hg>=A('0.09999999') and hg<A('.100001')
    s=20*hg/(1+20*hg)
    def gap(x,z):
        # The grid cancels exactly on the affine layer, including at the hinge.
        base=[a0*x+a1*z+d for a0,a1,_,d in rows]
        dry=[q.tanh() for q in base]
        end=[(q+a2*s).tanh() for q,(_,_,a2,_) in zip(base,rows)]
        dy=[a2*(1-q*q) for q,(_,_,a2,_) in zip(dry,rows)]
        S=A(0)
        for coeff,bias,row in zip(g,t,lines):
            lo=(bias+sum(a*b for a,b in zip(row,dry))).tanh()
            hi=(bias+sum(a*b for a,b in zip(row,end))).tanh()
            d=(1-lo*lo)*sum(a*b for a,b in zip(row,dy))
            S+=coeff*((hi-lo)/hg-20*d)
        return S
    return gap
def arc_bounds(data):
    q=[tuple(map(Q,r)) for r in data['knots']];N=len(q)-1;h=Q(data['duration'])/N
    assert N==4096 and h>0
    for i in range(2842,N):
        x,p,f,w,g=q[i];X,P,F,W,G=q[i+1]
        radius=[x,x+h*p/5,x+2*h*p/5+h*h*f/20,X-2*h*P/5+h*h*F/20,X-h*P/5,X]
        radial=[(b-a)*5/h for a,b in zip(radius,radius[1:])]
        trans=[w,w+g*h/3,W-G*h/3,W]
        assert min(radial)>0 and min(trans)>0
        pr=hull(radial);v=hull(trans)
        z=pr/(pr*pr+v*v).sqrt()
        yield i,hull(radius),z
def verify(tag,save=None):
    f=load(tag)
    points=[]
    for k,x,z in arc_bounds(json.load(open('improved.json'))):
        val=f(x,z)
        assert val>A('1.50') and val<A('3'),(k,val)
        def lo(p):return int((p.lower()*10**8).floor().unique_fmpz())
        def hi(p):return -lo(-p)
        points.append([k,lo(x),hi(x),lo(z),hi(z),lo(val),hi(val)])
    assert len(points)==1254
    if save:
        Path(save).write_text('index,x_low,x_high,z_low,z_high,deficit_low,deficit_high\n'+''.join(','.join(map(str,row))+'\n' for row in points))
    print('SLOPE',tag,len(points),min(r[5] for r in points),max(r[6] for r in points),'scale=1e8',flush=True)
if __name__=='__main__':verify(sys.argv[1],sys.argv[2] if len(sys.argv)>2 else None)
