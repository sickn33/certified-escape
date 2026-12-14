from fractions import Fraction as Q
from pathlib import Path
from math import comb,lcm,isqrt,gcd
from flint import fmpz_poly as Z
if not __debug__:raise RuntimeError('Assertions must be enabled')
mu=Q('398600.44');R=Q('6578.137')*Q('140.56362666731277')
b=Q('.001888')*R*R/(2028*mu)
c2=Q('41.0898635')**2*R/mu
cl=Q('62.58262');ch=Q('62.582621')
hl=Q('.1');hh=Q('.100001');xa=Q('.99999999')
b1=b/(1+hh)
class B:
    # V[k] / D is the kth Bernstein coefficient times binom(degree,k).
    __slots__=('n','D','V')
    def __init__(self,row):
        self.n=len(row)-1
        self.D=lcm(*(q.denominator for q in row))
        self.V=Z([comb(self.n,k)*int(q*self.D) for k,q in enumerate(row)])
    @classmethod
    def raw(cls,n,d,v):
        h=cls.__new__(cls)
        h.n,h.D,h.V=n,d,v
        return h
    def __mul__(self,other):
        if not isinstance(other,B):return B.raw(self.n,self.D*other.denominator,self.V*other.numerator)
        return B.raw(self.n+other.n,self.D*other.D,self.V*other.V)
    __rmul__=__mul__
    def __add__(self,other):
        if not isinstance(other,B):other=B([other])
        if self.n<other.n:return other+self
        d=lcm(self.D,other.D)
        p=self.V*(d//self.D)+other.V*(d//other.D)*Z([1,1])**(self.n-other.n)
        return B.raw(self.n,d,p)
    __radd__=__add__
    def __neg__(self):return self*(-1)
    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return -self+x
    def dt(self,dt):
        v=Z([(i+1)*self.V[i+1]-(self.n-i)*self.V[i] for i in range(self.n)])
        return B.raw(self.n-1,self.D*dt.numerator,v*dt.denominator)
    def pos(self):
        return all(q>0 for q in self.V.coeffs()) and len(self.V)==self.n+1
    def endpoint(self,right):
        return Q(int(self.V[self.n if right else 0]),self.D)
def cubic(v,d,w,g,h):
    return B([v,v+d*h/3,w-g*h/3,w])
def arc(l,r,h):
    x,p,f,w,g=l;X,P,F,W,G=r
    a=B([x,x+h*p/5,x+2*h*p/5+h*h*f/20,X-2*h*P/5+h*h*F/20,X-h*P/5,X])
    q=a.dt(h);v=cubic(w,g,W,G,h)
    series=a,q,q.dt(h),v,v.dt(h)
    assert [t.endpoint(0) for t in series]==l and [t.endpoint(1) for t in series]==r
    return series
