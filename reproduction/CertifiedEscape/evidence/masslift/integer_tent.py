"""Independent integer interval proof on the outward section at a fixed residual mass. No MPFR or libm."""
from fractions import Fraction as R
from pathlib import Path
from math import isqrt, factorial
from functools import lru_cache
from heapq import heappush,heappop
import json,sys,hashlib,itertools
if not __debug__:raise RuntimeError('Assertions required')
F=108;S=1<<F
U=R('398600.44')/(R('6578.137')*R('140.56362666731277'))
GRID='3ee48af8a2be0b887d118162129c6c21f06d72299cb1989dcdcfd2d15eb24aa9'
ORDER=18
assert 2*S<16**(ORDER+1)*factorial(ORDER+1)
def quot_up(a,b):return -((-a)//b)
@lru_cache(maxsize=16384)
def tanh_bounds(a):
    if a<0:
        l,h=tanh_bounds(-a)
        return -h,-l
    if a==0:return 0,0
    assert a<1_000*S
    # y=2a/(S 2^k) <= 1/16. One integer unit covers the whole exponential tail.
    k=max(0,(32*a-1).bit_length()-F)
    d=S<<k
    assert 32*a<=d
    l=h=u=v=S
    for j in range(1,ORDER+1):
        u=(u*2*a)//(j*d);v=quot_up(v*2*a,j*d)
        l+=u;h+=v
    h+=1
    for _ in range(k):
        l=l*l//S;h=quot_up(h*h,S)
    return S-quot_up(2*S*S,S+l),S-2*S*S//(S+h)
class I:
    __slots__=('l','h')
    def __init__(self,l,h=None):
        if h is None:
            v=R(l)*S
            self.l=v.numerator//v.denominator;self.h=quot_up(v.numerator,v.denominator)
        else:
            assert type(l)==type(h)==int and l<=h
            self.l=l;self.h=h
    def __add__(self,b):
        if not isinstance(b,I):b=I(b)
        return I(self.l+b.l,self.h+b.h)
    __radd__=__add__
    def __neg__(self):return I(-self.h,-self.l)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        if not isinstance(b,I):b=I(b)
        a,c=self.l,self.h;x,y=b.l,b.h
        t=(a*x,a*y,c*x,c*y)
        return I(min(t)//S,quot_up(max(t),S))
    __rmul__=__mul__
    def tanh(self):
        return I(tanh_bounds(self.l)[0],tanh_bounds(self.h)[1])
    def choose(self,a,b):
        return b if self.l>=0 else a if self.h<=0 else (a+b)/2
    @classmethod
    def span(cls,a,b):return cls(cls(a).l,cls(b).h)
zero=I(0);one=I(1)
class Section:
    strict=False
    def __init__(self,path,tag,ppm):
        data=(path/'best.json').read_bytes()
        assert hashlib.sha256(data).hexdigest()==GRID
        d=json.loads(data)
        self.x=list(map(R,d['x']));self.z=list(map(R,d['z']))
        assert self.x[17]<R('.999999')<R('1.000001')<self.x[18]
        assert self.z[10]==0 and self.z[-1]==1 and all(a<b for a,b in zip(self.z,self.z[1:]))
        assert type(ppm)==int and 0<=ppm<=100000 and R(d['span'])==R(.1)
        excess=R(ppm,10**6)
        assert 0<=ppm<=5000
        assert min(R('.07')*R('.15'),R('.038')*(self.z[13]-R('.25')),R('.22')*(R('.71')-(self.z[15]+self.z[16])/2),(R('.0125')-excess))>R('.0045')
        g=excess/R(d['span'])
        assert 0<=g<=1
        table=[[(1-g)*R(u)+g*R(v) for u,v in zip(a,b)] for a,b in zip(d['U'][-3:],d['H'][-3:])]
        self.mass=I(excess/(excess+R(1,20)))
        self.coeff={}
        def power(a,b,c):return [a,4*b-3*a-c,2*a-4*b+2*c]
        for j in range(10,20):
            rows=[power(*row[2*j:2*j+3]) for row in table]
            self.coeff[j]=[list(map(I,power(*v))) for v in zip(*rows)]
        self.net=[]
        if tag in ('zero','grid'):return
        p=list(map(float,(path/(tag+'.net')).read_text().split()))
        assert len(p) in (113,217) and all(abs(x)<=100 for x in p)
        width=8 if len(p)==113 else 12
        pos=0
        for a,b in [(3,width),(width,width),(width,1)]:
            v=list(map(I,p[pos:pos+(a+1)*b]))
            self.net.append([(v[j*a:(j+1)*a],v[a*b+j]) for j in range(b)])
            pos+=(a+1)*b
        assert pos==len(p)
    def raw(self,j,x,t):
        x0=self.x[17];dx=self.x[18]-x0
        dz=self.z[j+1]-self.z[j]
        z=I(self.z[j])+t*I(dz)
        r=(x-I(x0))*I(1/dx)
        def poly(c):return c[0]+r*(c[1]+r*c[2])
        def slope(c):return c[1]+2*r*c[2]
        A,B,C=self.coeff[j]
        g=poly(A)+t*(poly(B)+t*poly(C))
        p=(slope(A)+t*(slope(B)+t*slope(C)))*I(1/dx)
        q=poly(B)+2*t*poly(C)
        if not self.net:return g,p,q
        layer=[(x,one,zero),(z,zero,I(dz)),(self.mass,zero,zero)]
        for idx,weights in enumerate(self.net):
            output=[]
            for row,b in weights:
                v=b;u=w=zero
                for c,(a,r,s) in zip(row,layer):
                    v+=c*a;u+=c*r;w+=c*s
                if idx<2:
                    v=v.tanh();der=1-v*v
                    u=u*der;w=w*der
                output.append((v,u,w))
            layer=output
        return g+v,p+u,q+w
    def eval(self,j,x,t):
        val,dx,dt=self.raw(j,x,t)
        if self.capped:return val-I(R('.0045')),dx,dt
        if self.strict:return val,dx,dt
        k=I(R(998,1000000))
        intercept=I(R(1,10) if self.mode else 0)
        slope=I(R(9,10) if self.mode else R(27,25))
        dz=I(self.z[j+1]-self.z[j])
        z=I(self.z[j])+t*dz
        factor=k*(intercept+slope*z)
        return val-x*factor,dx-factor,dt-x*k*slope*dz
    def both(self,shell):
        rows=[]
        for i in [0,1]:
            self.mode=i
            rows.append(self.enclose(shell))
        return [max(x[0] for x in rows),max(x[1] for x in rows),sum(x[2] for x in rows)]
    def enclose(self,shell=True):
        assert not shell
        queue=[];count=0;best=-10**30*S
        radius=R(1,10**6) if shell else R(0)
        xlo=1-radius;xhi=1+radius
        def put(j,a,b):
            nonlocal count,best
            x=I.span(xlo,xhi);v=I.span(a,b)
            assert not (j==15 and a<R(1,2)<b)
            self.capped=j in (13,14) or (j==15 and b<=R(1,2))
            g,p,q=self.eval(j,x,v)
            xc=p.choose(xlo,xhi);vc=q.choose(a,b)
            gc=self.eval(j,I(xc),I(vc))[0]
            best=max(best,gc.l)
            high=min(g.h,(gc+(x-I(xc))*p+(v-I(vc))*q).h)
            count+=1
            heappush(queue,(-high,count,j,a,b))
        for j in range(10,20):
            for i in range(4):put(j,R(i,4),R(i+1,4))
        def speed(e):return isqrt(int(R(e,S)*U*10**24))
        while True:
            high=-queue[0][0]
            assert 0<best<=high and count<4000,(count,best/S,high/S,queue[0][2],float(queue[0][3]),float(queue[0][4]))
            if speed(high)==speed(best):break
            _,_,j,a,b=heappop(queue);mid=(a+b)/2
            put(j,a,mid);put(j,mid,b)
        return [speed(best),speed(high)+1,count]
