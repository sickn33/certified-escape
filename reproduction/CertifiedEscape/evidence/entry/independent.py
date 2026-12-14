"""Independent incoming probes. Arb with direct tensor evaluation and exact Bernstein forces."""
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
from flint import arb,ctx
from pathlib import Path
import hashlib
ctx.prec=192
def ball(q):
    r=F(q)
    return arb(r.numerator)/r.denominator
def cell(u,points):
    C=[i for i in range(len(points)-1) if ball(points[i])<u<ball(points[i+1])]
    assert len(C)==1
    i=C[0]
    t=(u-ball(points[i]))/(ball(points[i+1])-ball(points[i]))
    return [(2*i,(2*t-1)*(t-1)),(2*i+1,4*t*(1-t)),(2*i+2,t*(2*t-1))]
def test(table,a,T,R,mu,b,amt):
    x,p,_,w,_=map(ball,a)
    c=ball('41.0898635')*(ball(R)/ball(mu)).sqrt()
    n=1+ball(T)*ball(b)/c
    d=(n-1)/ball(table['span'])
    assert 0<d<1
    E=p*p+w*w
    z=p/E.sqrt()
    s=arb(0)
    for i,wi in cell(x,table['x']):
        for j,wj in cell(z,table['z']):
            s+=wi*wj*((1-d)*ball(table['U'][i][j])+d*ball(table['H'][i][j]))
    assert s+2/x-E>ball(amt)
    L=ball('1.000003')
    assert p*p>2*(L-x)*(ball(b)+ball('.001')+1/(L*x))
    return int(((s+2/x-E)*10**9).floor().unique_fmpz())
def run(name,velocity,amt,goal):
    assert __debug__
    data=Path('best.json').read_bytes()
    assert hashlib.sha256(data).hexdigest()=='3ee48af8a2be0b887d118162129c6c21f06d72299cb1989dcdcfd2d15eb24aa9'
    d=json.loads(Path(name+'.json').read_text())
    knots=[list(map(F,r)) for r in d['knots']]
    T=F(d['duration'])
    N=len(knots)-1
    h=T/N
    R=F('6578.137')*F('140.56362666731277')
    mu=F('398600.44')
    b=F(1888,10**6)*R**2/(2028*mu)
    c=F('62.58262')
    assert c*c*mu/R<(F('9.80665')*4190/1000)**2
    assert knots[0][0]==F('.99999999') and knots[0][1]==F(velocity) and knots[0][3]>0
    assert T>0 and knots[-1][0]==1 and knots[-1][1]>0
    assert N==4096 and F('1.0000001')+b*T/c<F('1.04')
    gap=test(json.loads(data),knots[0],T,R,mu,b,amt)
    energy=(knots[-1][1]**2+knots[-1][3]**2-2)*mu/R
    assert energy>F(goal)**2
    for i,((x,u,a,w,g),(X,U,A,W,G)) in enumerate(zip(knots,knots[1:])):
        r=B([x,x+h*u/5,x+2*h*u/5+h*h*a/20,X-2*h*U/5+h*h*A/20,X-h*U/5,X])
        v=B([w,w+h*g/3,W-h*G/3,W])
        assert v.pos()
        assert (r-F('6378.137')/R).pos()
        assert (B([1])-r).pos() if i<N-1 else r.diff().pos()
        cap=B([F('1.0000001')+b*(T-h*j)/c for j in [i,i+1]])
        p=r*r*r.diff().diff()*(1/h**2)-r*v*v+1
        q=r*(r*v).diff()*(1/h)
        assert (r*r*r*r*(b*b)-cap*cap*(p*p+q*q)).pos(),i
    print(name,N,gap,isqrt(int(energy*10**24)),flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    run('near','-.0945',F(2,3),'1.730797134')
    run('far','-.152',F(681,10000),'1.732419589')
