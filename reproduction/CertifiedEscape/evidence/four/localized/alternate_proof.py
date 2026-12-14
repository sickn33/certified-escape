"""Independent radial-history verification by operations on Bernstein ordinates.
No use of deficit.calc, its polynomial class, or power-basis differentiation.
"""
from fractions import Fraction as R
from flint import fmpz_poly as Z
from math import comb,lcm,isqrt,gcd
from functools import lru_cache
from pathlib import Path
import json
from history import lines
if not __debug__:raise RuntimeError('Assertions required')
@lru_cache(None)
def elevate(d):return Z([1,1])**d
class Poly:
    # v[i] = den * binomial(n,i) * i-th Bernstein ordinate
    def __init__(self,a,b=0,c=None):
        if c is None:
            v=R(a)
            self.n=0;self.den=v.denominator;self.v=Z([v.numerator])
        else:
            self.n=a
            factor=gcd(b,int(c.content()))
            self.den=b//factor
            self.v=c//factor if factor>1 else c
    @classmethod
    def encoded(cls,a):
        n=len(a)-1
        assert n in (14,17) and all(type(x)==int for x in a)
        return cls(n,10**14,Z([sum(a[k]*comb(n-k,i-k) for k in range(i+1)) for i in range(n+1)]))
    def __add__(self,other):
        if not isinstance(other,Poly):other=Poly(other)
        n=max(self.n,other.n)
        den=lcm(self.den,other.den)
        return Poly(n,den,self.v*elevate(n-self.n)*(den//self.den)+other.v*elevate(n-other.n)*(den//other.den))
    __radd__=__add__
    def __mul__(self,other):
        if not isinstance(other,Poly):other=Poly(other)
        return Poly(self.n+other.n,self.den*other.den,self.v*other.v)
    __rmul__=__mul__
    def __sub__(self,other):return self+other*(-1)
    def __rsub__(self,other):return self*(-1)+other
    def __pow__(self,p):
        assert type(p)==int and p>=0
        return Poly(self.n*p,self.den**p,self.v**p)
    def dx(self):return Poly(self.n-1,self.den,Z([(j+1)*self.v[j+1]-(self.n-j)*self.v[j] for j in range(self.n)]))
    def primitive(self):
        val=[R(0)]
        for i in range(self.n+1):
            val.append(val[-1]+R(int(self.v[i]),self.den*comb(self.n,i)*(self.n+1)))
        scale=lcm(*(x.denominator for x in val))
        return Poly(self.n+1,scale,Z([int(v*scale)*comb(self.n+1,i) for i,v in enumerate(val)]))
    def stripped(self,n):
        assert all(not self.v[i] for i in range(n)) and self.n>=n
        return Poly(self.n-n,self.den,Z([self.v[i+n] for i in range(self.n+1-n)]))
    def final(self):return R(int(self.v[self.n]),self.den)
    def positive(self,closed=False):
        if not closed:assert self.v[0]>0 and self.v[self.n]>0
        assert all(z>=0 for z in self.v.coeffs())
    def integral(self):
        return sum(R(int(self.v[i]),self.den*comb(self.n,i)*(self.n+1)) for i in range(self.n+1))
w=Poly(1,1,Z([0,1]))
def root(v):
    D=10**14
    r=R(isqrt(int(v*D**2))+1,D)
    assert (r-R(1,D))**2<=v<r*r
    return r
def down(v):
    D=10**15
    return R(v.numerator*D//v.denominator,D)
def verify(row,i,j,a,d):
    assert row[:2]==[i,j] and type(row[2])==int and len(row)==8
    h=R(row[2],10**12);assert 0<h<=R('.46')
    X,J,k,F,U=[Poly.encoded(x) for x in row[3:]]
    q=w*F;phi=q.dx();G=(2*q*k).primitive()
    H=G.stripped(2);A=G.final();g=phi.dx().stripped(1)
    assert F.v[0]==F.den and A>0 and X.dx().final()==0
    phi.positive();k.positive();(F-R(3,4)).positive()
    assert R('.945')<=a<d<=1
    xlo=a-R('.0001')
    (X-xlo).positive();(1-X).positive(True)
    ub=min(max(t,p+v*(1-a)) for l,t,p,v,z in lines() if l<=a)
    lb=J.final()-R('.0018')
    assert lb<ub<=2 and lb>2*h
    u=(lb*h)**2
    assert (4+3*u*(lb*lb-1))**2>=16*(1+u)**3 and 4+3*u*(lb*lb-1)>0
    lo=lb-2*h;hi=ub+2*h
    assert lo>0 and 3*lo*lo>2 and h*h*hi*hi<2*xlo**4
    (J-lo).positive();(hi-J).positive()
    (8*a*k*F-h*h*(1+hi**2/a**3)*H).positive(True)
    rs=R('6578.137')*R('140.56362666731277');mu=R('398600.44')
    b=R(1888,10**6)*rs**2/(2028*mu)
    c=R('62.582621')
    assert (c-R(1,10**6))**2<(R('9.80665')*R(4190,1000))**2*rs/mu<c*c
    excess=R(1,250);D=b*h/R('62.58262')
    assert 0<b<2 and b*b*(1+D**2)/4+b*D<b/(1+excess+D)
    V=U-R(1,10**7)
    V.positive()
    U02=F**2+(h*w*H*X)**2
    (U**2-U02).positive(True);(U02-V**2).positive(True)
    dr=R(21,5000);dt=dr;eps=R(1,250)
    for sign,weight,mass in [(1,U,1+excess+D*(1-w)),(-1,V,1+b*h/c*(1-w))]:
        weight.positive();mass.positive()
        # Check both signs of the reference radial residual,
        # the torque residual and the first variation.
        B=X.dx().dx()*(1/h**2)*X**3-J**2+X
        ((dr*X**3+sign*B)*weight*mass+sign*b*F*X**3).positive()
        ((dt-sign*J.dx()*(1/h))*weight*mass+sign*b*h*w*X**2*H).positive()
        grad=(3*k**2*X**5-2)*F+g*(1/h**2)*X**3
        ((eps*X**3+sign*grad)*weight*mass+sign*b*(h*w*H)**2*X**4).positive()
    C=17
    (2*C*F-6*F**2*(k**2+1/xlo**4)-b*(h*w*H)**2).positive()
    slope=2*hi/xlo**3
    e1=max(abs(X.final()-a),abs(X.final()-d))
    e2=max(abs(J.final()-lb),abs(J.final()-ub))
    den=1-h*h*(root(R(1,48))/xlo+h*slope*(2+1/xlo)*root(R(1,720)))
    assert den>0
    v0=(root(R(2))*e1+h*h*(slope*e2*root(R(1,120))+dr*root(R(1,96))+h*slope*dt*root(R(1,1440))))/den
    v1=2*h*h*root((R(1,48)+h*h*slope*slope/720)*R(4,3))/den
    assert C*v1**2<1
    qopt=v1*(2*C*v0+eps)/(2-2*C*v1**2)
    assert qopt>0
    norm=v0+v1*qopt
    excess_cost=eps*norm+C*norm**2-qopt**2
    z=1-X
    inv=sum((i+1)*z**i for i in range(9))+R(1,10**9)
    (inv*X**2-1).positive(True)
    offset=(q*(k*k*X**3+inv)+phi.dx()*(X-1)*(1/h**2)).integral()
    def az(m):
        tt=(w-1)*(b*h/(m*c))
        poly=Poly(1)
        for _ in range(8):poly=1+tt*poly
        return b*(q*0+w*U*poly).integral()/m
    t0=az(R(1));t1=az(1+excess)
    assert t0>t1>0
    return a,-down(-lb),-down(-(offset+t0+excess_cost)/A),-down(-phi.final()/(h*h*A)),down((t0-t1)/(A*excess))
if __name__=='__main__':
    from sections import settings,down as sqrtdown
    from deficit import calc
    for i in (12,10,8,5):
        d=settings(i);L=d['L']
        rows=json.loads(Path('accepted%02d.json'%i).read_text())
        for row in rows:
            j=row[1];lo=sqrtdown(1-2*L*R(j+1,256),10**13);hi=sqrtdown(1-2*L*R(j,256),10**13)+R(1,10**13)
            assert verify(row,i,j,lo,hi)==calc(row,i,j,lo,hi)
        print('BERNSTEIN_WINDOW_PASS',i,len(rows),flush=True)
