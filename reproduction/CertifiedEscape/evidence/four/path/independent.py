"""Audit each physical flight in weighted Bernstein form. Also prove that
the designated radial zero is the last one and that the time limit is tight.
"""
from fractions import Fraction as F
from pathlib import Path
import json,sys
from math import comb,lcm,isqrt
from flint import fmpz_poly
if not __debug__:raise RuntimeError('Assertions required')
class Curve:
    def __init__(self,y):
        self.n=len(y)-1
        self.d=lcm(*(q.denominator for q in y))
        self.v=fmpz_poly([int(t*self.d)*comb(self.n,i) for i,t in enumerate(y)])
    @classmethod
    def from_poly(cls,v,d,n):
        c=cls.__new__(cls)
        c.n=n;c.d=d;c.v=v
        return c
    def dt(self,h):
        q=fmpz_poly([(i+1)*self.v[i+1]-(self.n-i)*self.v[i] for i in range(self.n)])
        return self.from_poly(q*h.denominator,self.d*h.numerator,self.n-1)
    def __mul__(self,other):
        if not isinstance(other,Curve):other=Curve([other])
        return self.from_poly(self.v*other.v,self.d*other.d,self.n+other.n)
    def __add__(self,x):
        if not isinstance(x,Curve):x=Curve([x])
        m=max(x.n,self.n)
        a=fmpz_poly([1,1])
        return self.from_poly(self.v*a**(m-self.n)*x.d+x.v*a**(m-x.n)*self.d,self.d*x.d,m)
    def __sub__(self,x):return self+x*(-1)
    def positive(self,allow_initial=False):
        if allow_initial and self.v[0]!=0:return False
        return all(self.v[j]>0 for j in range(int(allow_initial),self.n+1))
def replay(d,t):
    assert d['target']==t and len(d['segments'])==2
    R=F('6578.137')*F('140.56362666731277'); mu=F('398600.44')
    a=F('0.001888')*R*R/(2028*mu); ex=F('62.58262')
    assert ex**2<F('41.0898635')**2*R/mu
    incoming,outgoing=d['segments'];t2=F(outgoing['duration'])
    T=F(incoming['duration'])+t2
    assert t2==F(t,100) and T>t2>0 and F('1.0000001')+T*a/ex<F('1.04')
    prev=None;elapsed=0;count=0
    for side,arc in enumerate((incoming,outgoing)):
        flight=[list(map(F,row)) for row in arc['knots']]
        N=len(flight)-1;assert N>0
        h=F(arc['duration'])/N
        x,p,_,w,_=flight[0]
        if side:
            assert (x,p,w)==prev and p==0
        else:assert x==F('.99999999') and p==0 and F('1.001')<w<F('1.6965')
        for i,(l,r) in enumerate(zip(flight,flight[1:])):
            x,p,f,w,g=l;X,P,D,W,G=r
            q=Curve([x,x+h*p/5,x+2*h*p/5+h*h*f/20,X-2*h*P/5+h*h*D/20,X-h*P/5,X])
            v=Curve([w,w+g*h/3,W-G*h/3,W])
            assert (q-F('6378.137')/R).positive() and v.positive()
            assert (Curve([1])-q).positive() if not (side and i==N-1) else X==1
            if side:assert q.dt(h).positive(i==0)
            m=Curve([F('1.0000001')+a*(T-elapsed-k*h)/ex for k in (i,i+1)])
            ar=q*q*q.dt(h).dt(h)-q*v*v+1
            at=q*(q*v).dt(h)
            assert (q*q*q*q*(a*a)-m*m*(ar*ar+at*at)).positive()
            count+=1
        elapsed+=h*N
        prev=X,P,W
    assert elapsed==T and X==1 and P>0 and count==768
    return isqrt(int((P*P+W*W-2)*mu/R*10**24))
if __name__=='__main__':
    for p in sys.argv[1:]:
        t=int(Path(p).stem[3:]);print('OUTWARD_EXACT',t,replay(json.load(open(p)),t))
