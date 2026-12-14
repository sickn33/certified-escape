"""Artificial test path in the strict-rate proof. Direct arithmetic in Bernstein form on [0,1]. Integer-scaled polynomial products."""
import json,sys
from fractions import Fraction as F
from math import comb,lcm,isqrt
from flint import fmpz_poly as Z
class B:
    # numerator coefficients are Bernstein ordinates times binomial weights
    def __init__(self,a):
        self.n=len(a)-1
        self.d=lcm(*(x.denominator for x in a))
        self.v=Z([int(t*self.d)*comb(self.n,i) for i,t in enumerate(a)])
    @classmethod
    def raw(cls,n,d,v):
        b=cls.__new__(cls)
        b.n,b.d,b.v=n,d,v
        return b
    def __mul__(self,other):
        if not isinstance(other,B):other=B([other])
        return B.raw(self.n+other.n,self.d*other.d,self.v*other.v)
    __rmul__=__mul__
    def __add__(self,other):
        if not isinstance(other,B):other=B([other])
        if self.n<other.n:return other+self
        y=other.v*Z([1,1])**(self.n-other.n)
        return B.raw(self.n,self.d*other.d,self.v*other.d+y*self.d)
    def __sub__(self,other):return self+other*(-1)
    def diff(self):
        return B.raw(self.n-1,self.d,Z([(k+1)*self.v[k+1]-(self.n-k)*self.v[k] for k in range(self.n)]))
    def pos(self):
        return all(self.v[k]>0 for k in range(self.n+1))
def run(path):
    if not __debug__:raise RuntimeError('Assertions required')
    d=json.load(open(path))
    knots=[list(map(F,r)) for r in d['knots']]
    T=F(d['duration'])
    N=len(knots)-1
    h=T/N
    R=F('6578.137')*F('140.56362666731277')
    mu=F('398600.44')
    b=F(1888,10**6)*R**2/(2028*mu)
    c=F('62.58262')
    assert c*c*mu/R<(F('9.80665')*4190/1000)**2
    assert knots[0][0]==F('.99999999') and knots[0][1]==0 and F('.53')<knots[0][3]<F('.54')
    assert T>0 and knots[-1][0]==1 and knots[-1][1]>0
    energy=(knots[-1][1]**2+knots[-1][3]**2-2)*mu/R
    assert N==4096 and F('1.0000001')+b*T/c<F('1.04')
    eta=F(999999,10**9)
    assert 0<eta<F(1,1000)
    assert energy>F('1.730022421')**2
    easy=0;direct=0
    for i,((x,u,a,w,g),(X,U,A,W,G)) in enumerate(zip(knots,knots[1:])):
        r=B([x,x+h*u/5,x+2*h*u/5+h*h*a/20,X-2*h*U/5+h*h*A/20,X-h*U/5,X])
        v=B([w,w+h*g/3,W-h*G/3,W])
        assert v.pos()
        assert (r-F('6378.137')/R).pos()
        assert (B([1])-r).pos() if i<N-1 else r.diff().pos()
        cap=B([F('1.0000001')+b*(T-h*j)/c for j in [i,i+1]])
        p=r*r*r.diff().diff()*(1/h**2)-r*v*v+1
        q=r*(r*v).diff()*(1/h)
        dr=r.diff()*(1/h)
        v2=dr*dr+v*v
        work=dr*p+v*q
        assert work.pos()
        # Need D*sqrt(v2) < eta cap^2 r^2 work. If D<0 the
        # conclusion already follows. Otherwise the squared test suffices.
        R2=r*r
        D=cap*cap*(p*p+q*q+R2*R2*(eta*eta/4))-R2*R2*(b*b)
        if (D*(-1)).pos():easy+=1
        else:
            Y=cap*cap*R2*work*eta
            if i==0:
                # The sign of D changes near radial rest. Bound speed by 0.54.
                assert (B([F(54,100)**2])-v2).pos() and (Y-D*F(54,100)).pos()
                direct+=1
            else:
                assert (Y*Y-D*D*v2).pos(),i
    print('RATE_BERNSTEIN_PASS',N,easy,direct,N-easy-direct,isqrt(int(energy*10**24)))
if __name__=='__main__':run('strict.json')
