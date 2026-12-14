"""Lower bound on the OUTWARD TRACE of every graph affine then flat in mass.
No spatial basis, network, grid samples, or optimality of the auxiliary paths
is assumed. All arithmetic after input parsing is exact. See THEOREM.md.
"""
import json,sys,hashlib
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
def verify_launch():
    assert cl*cl<c2<ch*ch and 62<cl
    ni=Q(3228,2028);ns=Q('1.585');re=Q('6378.137');ri=Q('6578.137')
    qi=Q('12.1');qa=Q('1.001')
    assert re<ri<R*xa<R and 11**2<R/ri<qi**2 and 1<1/xa<qa**2
    h=Q('.0001')
    assert (2*qi*h*R/ri)**2+Q(1,4)<1<(b/ni)**2
    assert 4*h<62*(ni-ns)/ni
    k=Q(1,5)
    assert 6*k*k+4*k*k/(11-qa)<Q('.4') and Q('.4')**2+k*k<(b/ns)**2
    assert 2*(qa-Q('.502'))<1 and xa**(-4)+Q(1,4)<Q('1.12')**2<(b/ns)**2
    assert qi-1+4*k+Q('1.12')<=Q('13.02')
    u=Q('13.02')/62
    assert 0<u<3 and Q('1.28')*(1+u+u*u/(2*(1-u/3)))<ns<ni
def parse(rows,n):
    assert isinstance(rows,list) and all(len(r)==n and all(isinstance(e,str) for e in r) for r in rows)
    return [[Q(v) for v in r] for r in rows]
def branch(path,tail,join,scale,extra=0):
    assert set(path)=={'duration','knots'}
    t=Q(path['duration']);r=parse(path['knots'],5);n=len(r)-1
    assert n>0 and t>0
    dt=t/n
    x,p,_,w,_=r[0]
    assert x==xa and p==0 and Q('.502')<w<Q('.6')
    final=1+hh+extra if tail else Q(1)
    virtual=tail and not physical
    assert (final if virtual else final+b*t/cl)<=Q('1.28')
    x,p,_,w,_=r[-1]
    assert x==join[0] and join[3]>0 and scale>0
    rho=w/join[3]
    assert p==rho*join[1] and (rho>=scale if not tail else rho==scale)
    for i,(l,h) in enumerate(zip(r,r[1:])):
        X,P,F,W,G=arc(l,h,dt)
        assert (X-Q('6378.137')/R).pos() and (1-X).pos() and W.pos()
        d=X*X
        A=d*F-X*W*W+1;C=d*G+X*W*P
        M=B([final]) if virtual else B([final+(t-j*dt)*b/cl for j in (i,i+1)])
        assert (d*d*(b*b)-M*M*(A*A+C*C)).pos(),('branch',i,tail)
    return n
def joint(seg,l,r,h,k,last,extra):
    X,P,F,W,G=seg
    assert (X-Q('6378.137')/R).pos() and P.pos() and W.pos()
    assert (X.endpoint(1)==1 if last else (1-X).pos())
    rho=[cubic(l[j],l[j+1],r[j],r[j+1],h) for j in (0,2)]
    assert all(v.pos() for v in rho)
    if physical:assert (rho[1]-Q('.85')).pos()
    if not hl:assert l[:2]==l[2:] and r[:2]==r[2:]
    Y=P*P+W*W
    C=P*F+W*G
    D=X*(X*(W*F-P*G)-W*Y)
    d=X*X
    for i,(a,force) in enumerate(zip(rho,[b,b/(1+hh+extra)])):
        along=d*(a*a.dt(h)*Y+a*a*C)+P
        normal=D*a*a+W
        rhs=d*d*Y*(force*force)-normal*normal
        if i or not hl:
            assert (rhs-along*along).pos(),('joint high',k)
        else:
            diff=d*Y*(a*a-rho[1]*rho[1])
            base=a*along
            for gamma in (b/(2*cl*hl),b/(2*ch*hh)):
                A=base+diff*gamma
                # Squared norm is convex in gamma. Both endpoints suffice.
                assert (a*a*rhs-A*A).pos(),('joint low',k,gamma)
def verify(ref,obj,left,right,floor="1731.000000"):
    global hl,hh,physical
    assert 0<=left<=230000 and ((left<right and right<=230000) or (left==230000 and right==-1))
    physical=right==-1
    hl=Q(left,1000000); hh=hl if physical else Q(right,1000000)
    if not hl:assert len(obj["stages"])==1
    verify_launch()
    assert set(obj)=={'launch','stages'} and set(ref)=={'duration','knots'}
    r=parse(ref['knots'],5)
    N=len(r)-1;assert N>0
    h=Q(ref['duration'])/N
    assert h>0
    k0=obj['stages'][0]['k'];assert isinstance(k0,int) and 0<k0<N
    k=k0;dry=None;count=0
    for stage in obj['stages']:
        assert set(stage)=={'k','high','scales'} and stage['k']==k
        scales=parse(stage['scales'],4);assert 2<=len(scales)<=N-k+1
        if k==k0:count+=branch(obj['launch'],False,r[k],scales[0][0])
        else:assert dry==scales[0][0],('dry discontinuity',k)
        extra=b*h*(len(scales)-1)/(cl*Q('.85')) if physical else Q(0)
        count+=branch(stage['high'],True,r[k],scales[0][2],extra)
        for a,b0 in zip(scales,scales[1:]):
            joint(arc(r[k],r[k+1],h),a,b0,h,k,k+1==N,extra)
            k+=1
        dry=scales[-1][0]
    assert k==N
    x,p,_,w,_=r[-1];assert x==1 and p>0
    u=(dry*dry*(p*p+w*w)-2)*mu*10**6/R
    assert u>Q(floor)**2
    return dict(test='representation_floor',mass_h_min=str(hl),mass_h_max=str(hh),
                start=k0,launch_segments=count,outgoing_segments=N-k0,high_paths=len(obj['stages']),
                trace_floor_nm_s=isqrt(int(u*10**18)),threshold_um_s=int(Q(floor)*10**6))
if __name__=='__main__':
    import gzip
    print(json.dumps(verify(json.load(open('improved.json')),json.load(gzip.open(sys.argv[3])),int(sys.argv[1]),int(sys.argv[2]))))
