"""Independent, 112-bit Arb proof by squaring the full-thrust inequality.

The duration parameter never enters the branch-and-bound loop for contact.
Its complete interval is discharged using power-to-Bernstein conversion.
"""
from flint import arb as A,ctx,fmpq
import itertools,math,sys,os,time,json
from pathlib import Path
from math import comb
from functools import lru_cache
if not __debug__:raise RuntimeError('Assertions required')
ctx.prec=112
Z=A(0);O=A(1)
def dy(x):
    v=float(x)
    assert math.isfinite(v)
    w=A(v)
    assert w==A(fmpq(*v.as_integer_ratio()))
    return w
def frac(x,d):return A(x)/d
def interval(a,b):
    assert a<=b
    return A(a).union(A(b))
def hull(v):
    x=v[0]
    for b in v[1:]:x=x.union(b)
    return x
class Jet:
    # v encloses the physical box, c its centre value, g the first derivatives
    # with respect to the unit parameters on the whole box.
    __slots__=('v','c','g')
    def __init__(self,v,c,g):
        self.v=v;self.c=c;self.g=g
    def __add__(a,b):
        if not isinstance(b,Jet):return Jet(a.v+b,a.c+b,a.g)
        return Jet(a.v+b.v,a.c+b.c,tuple(x+y for x,y in zip(a.g,b.g)))
    __radd__=__add__
    def __neg__(a):return Jet(-a.v,-a.c,tuple(-x for x in a.g))
    def __sub__(a,b):return a+(-b)
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if not isinstance(b,Jet):
            return Jet(a.v*b,a.c*b,tuple(x*b for x in a.g))
        return Jet(a.v*b.v,a.c*b.c,tuple(x*b.v+y*a.v for x,y in zip(a.g,b.g)))
    __rmul__=__mul__
    def __truediv__(a,b):
        if not isinstance(b,Jet):return a*(O/b)
        val=a.v/b.v
        return Jet(val,a.c/b.c,tuple((x-val*y)/b.v for x,y in zip(a.g,b.g)))
    def __rtruediv__(a,b):
        val=b/a.v;s=-val/a.v
        return Jet(val,b/a.c,tuple(x*s for x in a.g))
    def sq(a):
        s=a.v*2
        return Jet(a.v**2,a.c**2,tuple(x*s for x in a.g))
    def sqrt(a):
        if not a.v>Z:raise ArithmeticError('root')
        v=a.v.sqrt();s=O/(2*v)
        return Jet(v,a.c.sqrt(),tuple(x*s for x in a.g))
    def tanh(a):
        v=a.v.tanh();s=1-v**2
        return Jet(v,a.c.tanh(),tuple(x*s for x in a.g))
    def clip(a,lo,hi):
        if a.v>hi:return Jet(hi,hi,tuple(Z for _ in a.g))
        if a.v<lo:return Jet(lo,lo,tuple(Z for _ in a.g))
        if a.v>lo and a.v<hi:return a
        return Jet(a.v.max(lo).min(hi),a.c.max(lo).min(hi),tuple(g.union(Z) for g in a.g))
def ind(l,h,n,j):
    return Jet(interval(l,h),(A(l)+h)/2,tuple(O if i==j else Z for i in range(n)))
def poly(t,v):
    # de Casteljau in the time fraction. Degree <= 3.
    a=v
    while len(a)>1:a=[x+t*(y-x) for x,y in zip(a,a[1:])]
    return a[0]
def sq(t):
    if isinstance(t,Jet):return t.sq()
    return t**2
def tanh(t):return t.tanh()
class Window:
    def __init__(self,j,limit=410,where='chosen'):
        assert 20<=j<48 and 0<limit<1000
        self.j=j;self.limit=limit
        self.span=32 if j<32 else 40 if j<40 else 48
        self.first=self.span-1-j
        tag='p%02d'%(self.span//4)
        self.w=list(map(dy,Path(tag+'.net').read_text().split()))
        assert len(self.w)==69
        v=Path(tag+'.in').read_text().splitlines()
        assert len(v)==259 and v[2]=='256'
        z=list(map(dy,(v[0]+' '+v[1]).split()))
        self.b,self.c,self.T,self.L,self.M,self.S,self.E,self.K,self.D,self.H=[interval(x,y) for x,y in zip(z[::2],z[1::2])]
        self.planes=[]
        for line in v[3:]:
            mode,l,h,u,x,y=map(dy,line.split())
            assert mode==0 and l<=h
            self.planes.append((l,h,u,x,y))
        val=Path(where,str(j)+'.coef').read_text().splitlines()
        assert len(val)==3
        d=int(val[0]);assert d in (1,2,3)
        self.terms=[]
        for row in val[1:]:
            a=list(map(dy,row.split()))
            assert len(a)==3*(d+1)+2*j+3
            W=[a[i*(d+1):(i+1)*(d+1)] for i in range(3)]
            G=[[self.span*d*(y-x)/(j+1) for x,y in zip(p,p[1:])] for p in W]
            v=a[3*(d+1):]
            self.terms.append((W,G,v[:j+2],v[j+2:]))
    def net(self,r,y,u,q,partials=False):
        a=[x-frac(1,2) for x in [r,y,u,q]]
        w=self.w;T=self.T
        f=self.E+4*T*q*(self.K+T*q)+(1+q)/250+w[-1]
        f+=sum(x*b for x,b in zip(a,w[64:68]))
        g=w[64:67]
        for j in range(8):
            A0=w[4*j:4*j+4]
            t=tanh(w[32+j]+sum(x*b for x,b in zip(a,A0)))
            t2=tanh(w[40+j]*t+w[48+j])
            f+=w[56+j]*t2
            if partials:
                v=(1-sq(t))*(1-sq(t2))*w[56+j]*w[40+j]
                g=[h+v*s for h,s in zip(g,A0)]
        return (f,*g)
    def add(self,r,y,u,theta,t):
        out=[]
        for W,G,v,m in self.terms:
            h=(theta+t)/(self.j+1)
            k,l,b=[poly(h,j) for j in W]
            kp,lp,bp=[poly(h,j) for j in G]
            left=m[t]/self.span
            right=2*(v[t+1]-v[t])-left
            delta=v[t]+theta*(left+theta*(right-left)/2)
            price=self.span*((1-theta)*left+theta*right)
            out.append((k*r+l*y+b*u-delta,kp*r+lp*y+bp*u-price,k,l,b))
        return out
    def upper(self,z):
        lam=(self.j+1-z-20)/28
        v=(816960+self.limit+215815*lam-11308*sq(lam)+2258*sq(lam)*lam)/1000
        R=frac(6578137,1000)*frac(14056362666731277,10**14)
        return sq(v)*R/398600440000
    def exit(self,y,l):
        y=y*((self.j+1-l)/self.span)
        C=[W[1][-1]*y-v[-1] for W,g,v,s in self.terms]
        term=self.net(Z,y,Z,O)[0]+(1-l)*C[0]+l*C[1]
        cap=self.upper(l)
        cut=1+4*(self.j+1-l)/400*(self.K+2*self.T)
        return [cap-term,cap-cut]
    def enter(self,i,a,b,l):
        q=(self.first+l)/self.span
        lo,hi,c,x,y=self.planes[i]
        # Degenerate slabs when R(q)<lo are harmless if discarded. Otherwise
        # clipping to the slab before rescaling preserves all real inlets.
        maxr=sq(1-q)*(1+self.D*q)
        if maxr.v<lo:return []
        r=lo+a*(maxr.clip(lo,hi)-lo)
        u=b*(1-q)*(1+self.H*q)
        B=self.net(r,Z,u,q)[0]
        c0,c1=self.add(r,Z,u,l,0)
        return [B+(1-l)*c0[0]+l*c1[0]-c-x*r-y*u]
    def flow(self,t,v,w,z,theta):
        T,L,M,S=self.T,self.L,self.M,self.S
        q=(theta+self.first+t)/self.span
        r=v*sq(1-q)*(1+self.D*q);y=w*(theta+t)/self.span;u=z*(1-q)*(1+self.H*q)
        s=u*S;p=y*M
        F,fr,fy,fu=self.net(r,y,u,q,True)
        x2=1-2*(r*L+T*(1-q)*p)
        inv=1/x2.sqrt()
        A0=F+inv;Y=A0+inv
        d=T*(fy/M-T*(1-q)*fr/L)
        b=self.b*(1-s)/(1-frac(19,20)*s)
        m=self.b*(20*T/(self.c*S))*sq(1-s)
        N=(4*T*T*Y+d*(x2*d-4*T*p)).sqrt()
        s0=T*Y.sqrt()/1000
        P=[];G=[];C=[];H=[];regular=[]
        for c,cp,k,l,cm in self.add(r,y,u,theta,t):
            h=T*(l/M-T*(1-q)*k/L)
            F1=F+c
            V=Y+c-sq(p)/x2
            if not (F1.v>0 and V.v>0):raise ArithmeticError('regular')
            if not (2*T*b.v*V.v.sqrt()+m.v*(fu.v+cm.v)>0):raise ArithmeticError('coast')
            P.append(s0+cp+d*c+h*(A0+c)-m*cm)
            G.append(4*T*T*c+h*(x2*(2*d+h)-4*T*p))
            C.append(c);H.append(h)
        # Quadratic interpolation exactly in the duration mixture.
        dh=H[1]-H[0]
        P.insert(1,(P[0]+P[1]-dh*(C[1]-C[0]))/2)
        G.insert(1,(G[0]+G[1]-x2*sq(dh))/2)
        BN=b*N;bb=sq(b)
        if not all(BN.v+p.v>0 for p in P):raise ArithmeticError('squared sign')
        A0,Am,A1=[2*BN*p-bb*g for p,g in zip(P,G)]
        p,r,h=P
        return [A0+sq(p),(A0+Am)/2+p*r,(A0+4*Am+A1+2*p*h+4*sq(r))/6,(A1+Am)/2+r*h,A1+sq(h)]
def prove(fn,n,limit):
    boxes=[([(0.,1.)]*n,0)]
    count=0
    while boxes:
        rect,depth=boxes.pop()
        count+=1
        assert count<=limit and depth<70,(count,depth,rect)
        a=[ind(l,h,n,j) for j,(l,h) in enumerate(rect)]
        score=[0]*n
        try:
            values=fn(*a)
            ok=True
            for v in values:
                if v.v>0:continue
                errors=[g*(h-l)/2 for g,(l,h) in zip(v.g,rect)]
                radii=[t.abs_upper() for t in errors]
                if v.c>sum(radii):continue
                assert not v.c<0,('negative',str(v.c),rect)
                ok=False
                for j,u in enumerate(radii):
                    score[j]=max(score[j],float(u))
            if ok:continue
        except ArithmeticError:pass
        j=max(range(n),key=lambda j:score[j] if depth%13!=12 and max(score)>0 else rect[j][1]-rect[j][0])
        lo,hi=rect[j];mid=(lo+hi)/2
        assert lo<mid<hi
        for p in [(lo,mid),(mid,hi)]:
            v=rect.copy();v[j]=p;boxes.append((v,depth+1))
    return count
def one(j):
    W=Window(j)
    a=sum(prove(lambda *v:W.enter(i,*v),3,5000) for i in range(256))
    z=prove(W.exit,2,50000)
    f=sum(prove(lambda *v:W.flow(i,*v),4,50000) for i in range(j+1))
    return j,a,z,f
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    t=time.time()
    with ProcessPoolExecutor(int(sys.argv[1])) as pool:
        for record in pool.map(one,list(map(int,sys.argv[2:])) or list(range(20,48))):
            print('SQUARE',*record,flush=True)
    print('ELAPSED',round(time.time()-t,1))
