"""Case 319 lower proof with Python integers. Power polynomials, then Bernstein conversion."""
import json,sys
from fractions import Fraction as R
from functools import lru_cache
from math import comb,lcm,isqrt
from pathlib import Path
if not __debug__:
    raise RuntimeError("Enable assertion checking")
MU=R("398600.44")
RI=R("6578.137")
RS=RI*R("140.56362666731277")
RE=R("6378.137")
B=R(".001888")*RS**2/(2028*MU)
C2=R("41.0898635")**2*RS/MU
C0=R("62.58262")
NF=R("1.0000001")
class P:
    """Ascending power coefficients of a polynomial in the local parameter [0,1]."""
    __slots__=("v","d")
    def __init__(self,x,d=None):
        if d is not None:
            self.v=x
            self.d=d
            return
        a=x if isinstance(x,list) else [x]
        self.d=lcm(*(c.denominator for c in a))
        self.v=[c.numerator*(self.d//c.denominator) for c in a]
    def __mul__(self,other):
        if not isinstance(other,P):other=P(other)
        q=[0]*(len(self.v)+len(other.v)-1)
        for j,y in enumerate(other.v):
            for i,x in enumerate(self.v):q[i+j]+=x*y
        return P(q,self.d*other.d)
    __rmul__=__mul__
    def __add__(self,other):
        if not isinstance(other,P):other=P(other)
        a,b=(self,other) if len(self.v)>=len(other.v) else (other,self)
        q=[c*b.d for c in a.v]
        for j,x in enumerate(b.v):q[j]+=a.d*x
        return P(q,a.d*b.d)
    __radd__=__add__
    def __neg__(self):return P([-x for x in self.v],self.d)
    def __sub__(self,o):return self+(-o)
    def __rsub__(self,o):return -self+o
    def dt(self,h):
        return P([i*x*h.denominator for i,x in enumerate(self.v) if i],self.d*h.numerator)
    def start(self):return R(self.v[0],self.d)
    def end(self):return R(sum(self.v),self.d)
    @staticmethod
    @lru_cache(None)
    def transform(n):
        # u^k = sum_{i=k}^n C(i,k)/C(n,k) B_i^n(u).
        D=lcm(*(comb(n,k) for k in range(n+1)))
        return D,[[comb(i,k)*(D//comb(n,k)) for k in range(i+1)] for i in range(n+1)]
    def lower(self):
        D,mat=self.transform(len(self.v)-1)
        v=min(sum(x*c for x,c in zip(self.v,row)) for row in mat)
        return (v*10**24)//(D*self.d)
def hermite(a,b,h):
    x,u,g,w,r=a
    X,U,G,W,S=b
    # Match the remaining endpoint value, slope and curvature by a small triangle.
    f=h*u
    l=g*h*h/2
    v=X-(x+f+l)
    m=h*U-(f+2*l)
    k=h*h*G-2*l
    radius=P([x,f,l,10*v-4*m+k/2,-15*v+7*m-k,6*v-3*m+k/2])
    trans=P([w,r*h,3*(W-w)-h*(2*r+S),2*(w-W)+h*(r+S)])
    dr=radius.dt(h);ddr=dr.dt(h);dw=trans.dt(h)
    assert [z.start() for z in (radius,dr,ddr,trans,dw)]==a
    assert [z.end() for z in (radius,dr,ddr,trans,dw)]==b
    return radius,dr,ddr,trans,dw
def launch(T,a):
    x,u,_,w,_=a
    assert T>0 and x==R(".99999999") and u==0 and R(".53")<w<R(".54")
    assert R(62)**2<C0**2<C2 and NF+B*T/C0<R("1.04")
    assert 0<RE<RI<RS*x<RS
    # Circular speed q_i is between 11 and 12.1, q_a between 1 and 1.001.
    qi=R("12.1");qa=R("1.001");ni=R(3228,2028);ns=R("1.29")
    assert 11**2<RS/RI<qi**2 and 1<1/x<qa**2
    # Two fixed-radius 1/2-slope ramps with speed loss 0.0001 and a variable hold.
    h=R(".0001")
    assert (2*qi*h*RS/RI)**2+R(1,4)<1<(B/ni)**2
    assert 4*h<62*(ni-ns)/ni
    # The spiral has one radial speed maximum. Its radial total variation is <=4k.
    k=R(1,5)
    assert 6*k*k+4*k*k/(11-qa)<R(".4")
    assert R(".4")**2+k*k<(B/ns)**2
    # Fixed x_a, tangential braking at 1/2 and a hold down to the dive mass.
    assert 2*(qa-w)<1 and x**(-4)+R(1,4)<R("1.12")**2<(B/ns)**2
    assert qi-1+4*k+R("1.12")<=R("13.02")
    v=R("13.02")/62
    assert 0<v<3 and R("1.04")*(1+v+v*v/(2*(1-v/3)))<ns
def check(data):
    assert set(data)=={"duration","knots"} and len(data["knots"])==4097
    assert isinstance(data["duration"],str) and all(len(row)==5 and all(isinstance(z,str) for z in row) for row in data["knots"])
    T=R(data["duration"]);knots=[list(map(R,r)) for r in data["knots"]]
    h=T/4096;launch(T,knots[0])
    x,u,_,w,_=knots[-1]
    assert x==1 and u>0
    energy=(u*u+w*w-2)*MU/RS
    endpoint=isqrt(int(energy*10**24))
    assert energy>R("1.729775385")**2
    smallest=[None]*5;where=[-1]*5
    def positive(test,idx,k):
        lo=test.lower()
        assert lo>0,('nonpositive Bernstein control',idx,k,lo)
        if smallest[idx] is None or lo<smallest[idx]:
            smallest[idx]=lo;where[idx]=k
    for i,(a,b) in enumerate(zip(knots,knots[1:])):
        r,p,dp,w,dw=hermite(a,b,h)
        positive(r-RE/RS,0,i)
        if i<4095:positive(1-r,1,i)
        else:positive(p,2,i)
        positive(w,3,i)
        m=P([NF+B*(T-i*h)/C0,-B*h/C0])
        x2=r*r
        radial=x2*dp-r*w*w+1
        transverse=x2*dw+r*p*w
        f=x2*x2*(B*B)-m*m*(radial*radial+transverse*transverse)
        positive(f,4,i)
    return dict(pieces=4096,exit_floor_nm_s=endpoint,lower_um_s=1729775385,
                lower_bounds_times_1e24=smallest,minimum_index=where,
                order=['inner_radius','outer_except_final','final_radial_speed','transverse_speed','cleared_thrust_polynomial'])
if __name__=='__main__':
    data=json.loads(Path(sys.argv[1] if len(sys.argv)>1 else 'improved.json').read_text())
    print(json.dumps(check(data),indent=2))
