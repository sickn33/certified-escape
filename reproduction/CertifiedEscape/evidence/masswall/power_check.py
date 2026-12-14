"""Independent audit of a mass-representation obstruction. FLINT rational
polynomials in power form, radial and transverse projections. No imports
from the Bernstein verifier or the shooting programs.
"""
import json,sys
from fractions import Fraction
from math import factorial,isqrt
from functools import lru_cache
from flint import fmpq as Q,fmpz_poly as Z,fmpq_poly as P
if not __debug__:raise RuntimeError('No optimized mode')
def rat(x):
    assert isinstance(x,str)
    a=Fraction(x)
    return Q(a.numerator,a.denominator)
def table(seq,n):
    assert len(seq)>=2 and all(len(row)==n for row in seq)
    return [tuple(map(rat,row)) for row in seq]
mu=rat('398600.44');R=rat('6578.137')*rat('140.56362666731277')
b=Q(1888,10**6)*R**2/(2028*mu)
c=Q(4190,1000)*rat('9.80665')
C0=rat('62.58262');C1=rat('62.582621')
lo=Q(1,10);hi=rat('.100001')
assert C0**2<c**2*R/mu<C1**2
s=P([0,1])
# Sign of i-th Bernstein coefficient of a degree-d polynomial f equals
# sign of sum_{j<=i} f_j (d-j)! d!/(i-j)!. This is a convolution.
@lru_cache(None)
def kernel(d):
    return Z([factorial(d)//factorial(i) for i in range(d+1)])
def pos(f):
    m=f.degree()
    assert m>=0
    q=f.numer()
    g=Z([q[j]*factorial(m-j) for j in range(m+1)])*kernel(m)
    return all(g[i]>0 for i in range(m+1))
def hermite(a,b,t):
    # Interpolate endpoints with a basis assembled on the two half-axes.
    def left(row,u,h):
        x,v,g=row
        return (1-u)**3*(x+u*(3*x+v*h)+u**2*(6*x+3*v*h+g*h**2/2))
    def side(pair,u,h):
        y,r=pair
        return (1-u)**2*(y+(2*y+h*r)*u)
    f=left(a[:3],s,t)+left(b[:3],1-s,-t)
    w=side(a[3:],s,t)+side(b[3:],1-s,-t)
    p=f.derivative()/t
    for end,row in enumerate((a,b)):
        assert (f(end),p(end),p.derivative()(end)/t,w(end),w.derivative()(end)/t)==row
    assert pos(f-rat('6378.137')/R) and pos(w)
    return f,p,w
def speed(a,b,slot,t):
    f,g=a[slot:slot+2];F,G=b[slot:slot+2]
    h=s*s*(3-2*s)
    r=f+(F-f)*h+t*s*(1-s)*((1-s)*g-s*G)
    assert r(0)==f and r(1)==F and r.derivative()(0)==g*t and r.derivative()(1)==G*t
    assert pos(r)
    return r
def projected(x,p,w,r,t):
    # New physical time satisfies d/dtau=r d/dt.
    u=r*p; v=r*w
    return 1+x*x*r*u.derivative()/t-x*v*v,x*r*(x*v).derivative()/t
def arrive(a,ft,joint,ratio):
    knots=table(a['knots'],5);n=len(knots)-1;duration=rat(a['duration'])
    dt=duration/n
    assert dt>0 and knots[0][0]==rat('.99999999') and knots[0][1]==0 and Q(53,100)<knots[0][3]<Q(3,5)
    assert ft or b*duration<C0*lo
    assert knots[-1][0]==joint[0] and ratio>0
    assert knots[-1][1]==joint[1]*ratio and knots[-1][3]==joint[3]*ratio
    for j,(l,r) in enumerate(zip(knots,knots[1:])):
        x,p,w=hermite(l,r,dt);assert pos(1-x)
        ar,at=projected(x,p,w,P([1]),dt)
        nmax=1+hi if ft else 1+b*dt*(n-j-s)/C0
        assert pos((b*x*x)**2-(nmax*ar)**2-(nmax*at)**2),j
    return n
def audit(reference,series):
    original=table(reference['knots'],5)
    n=len(original)-1;dt=rat(reference['duration'])/n
    assert dt>0
    j=series['stages'][0]['k'];assert 0<j<n
    index=j;last=None;counter=0
    for step in series['stages']:
        assert step['k']==j
        sec=table(step['scales'],4)
        if last is None:counter+=arrive(series['launch'],False,original[j],sec[0][0])
        else:assert last==sec[0][0]
        counter+=arrive(step['high'],True,original[j],sec[0][2])
        for a,b0 in zip(sec,sec[1:]):
            x,p,w=hermite(original[j],original[j+1],dt)
            assert pos(p) and (pos(1-x) if j+1<n else x(1)==1)
            y=speed(a,b0,0,dt);z=speed(a,b0,2,dt)
            hi_r,hi_t=projected(x,p,w,z,dt)
            assert pos((b*x*x/(1+hi))**2-hi_r**2-hi_t**2),j
            ar,at=projected(x,p,w,y,dt)
            coeff=x*x*(y*y-z*z)
            for denom in (C0*lo,C1*hi):
                u=coeff*b/(2*denom)
                assert pos((y*x*x*b)**2-(y*ar+p*u)**2-(y*at+w*u)**2),j
            j+=1
        last=sec[-1][0]
    assert j==n
    _,u,_,w,_=original[-1]
    result=(last**2*(u*u+w*w)-2)*mu*1000000/R
    flo=isqrt(int((result*10**18).floor()))
    assert result>rat('1731.086650')**2
    print('POWER_TRACE_FLOOR',flo,'nm/s',counter,n-index,flush=True)
if __name__=="__main__":audit(json.load(open('improved.json')),json.load(open('synthetic.json')))
