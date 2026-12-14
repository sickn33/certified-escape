"""Independent Bernstein proof on the timed domain. Works directly with the
domain inequalities, without the upper derivative bound used in trace.py.
"""
from fractions import Fraction as F
from math import isqrt
import sys
from pathlib import Path
sys.path.insert(0,str(Path('path').resolve()))
from independent import Curve as B
from sections import settings,slabs
assert __debug__
def closed(curve):return all(curve.v[j]>=0 for j in range(curve.n+1))
def replay(row,h,mode):
    assert h==row['hundredths'] in (5,8,10,12) and row['mode']==mode in (0,1)
    cfg=settings(h)
    T=F(h,100);L=cfg['L'];M=cfg['M'];S=cfg['S'];H=cfg['hh'];D=cfg['D']
    R=F('6578.137')*F('140.56362666731277');mu=F('398600.44')
    c2=(F('9.80665')*F(4190,1000))**2*R/mu
    thrust=F('0.001888')*R*R/(2028*mu)
    gamma=thrust/F('62.582621')
    assert gamma>0 and gamma**2*c2<thrust**2
    add=F(49999,10**8)*mode
    assert add>=0 and 2*add<=F(mode,1000)
    knots=[list(map(F,values)) for values in row['knots']]
    n=len(knots)-1;assert n==96
    dt=T/n
    x,p,_,w,_=knots[0]
    assert p==0 and w>0
    start=(1-x*x)/(2*L)
    slabs0=[piece for piece in slabs(h) if piece[0]<=start<=piece[1]]
    assert len(slabs0)==1
    _,_,a,b,d=slabs0[0]
    m=1+gamma*T
    u0=(m-1)/((m-1+F(1,20))*S)
    assert w*w-2/x<a+b*start+d*u0
    for i,(l,r) in enumerate(zip(knots,knots[1:])):
        x,p,f,w,g=l;X,P,G,W,Y=r
        rad=B([x,x+dt*p/5,x+2*dt*p/5+dt**2*f/20,X-2*dt*P/5+dt**2*G/20,X-dt*P/5,X])
        v=B([w,w+g*dt/3,W-Y*dt/3,W])
        vel=rad.dt(dt)
        assert v.positive() and rad.positive() and vel.positive(i==0)
        q=B([F(i,n),F(i+1,n)]);back=B([1])-q
        excess=back*(T*gamma);mass=excess+1
        assert closed(back*(q*H+1)*(excess+F(1,20))*S-excess)
        Pr=rad*vel
        assert closed(Pr) and closed(q*M-Pr)
        rL=(B([1])-rad*rad)*F(1,2)-Pr*back*T
        assert closed(rL) and closed(back*back*(q*D+1)*L-rL)
        ar=rad*rad*vel.dt(dt)-rad*v*v+1
        at=rad*((rad*v).dt(dt)-rad*add)
        assert (rad*rad*rad*rad*(gamma**2*c2)-mass*mass*(ar*ar+at*at)).positive()
    assert X==1 and P>0 and W>0
    return isqrt(int((P*P+W*W-2)*mu*10**24/R))
