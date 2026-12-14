"""Exact one-dimensional support-function proof on a window preceding radial rest."""
from fractions import Fraction as Q
from grid import RSOI,MU,R0
from math import comb,lcm,isqrt
from pathlib import Path
from functools import lru_cache
import json
from inlet import kernel
assert __debug__
B=Q('.001888')*RSOI**2/(2028*MU)
C=Q('62.583')
assert Q('62.5')**2<Q('41.0898635')**2*RSOI/MU<C*C and 0<B<2
class Poly:
    def __init__(self,a):
        self.v=a.v if isinstance(a,Poly) else list(map(Q,a if type(a) in (list,tuple) else [a]))
    def __add__(self,b):
        x,y=self.v,Poly(b).v
        return Poly([(x[i] if i<len(x) else 0)+(y[i] if i<len(y) else 0) for i in range(max(len(x),len(y)))])
    __radd__=__add__
    def __mul__(self,b):
        x,y=self.v,Poly(b).v
        c=[Q(0)]*(len(x)+len(y)-1)
        for i,v in enumerate(x):
            for j,u in enumerate(y):c[i+j]+=v*u
        return Poly(c)
    __rmul__=__mul__
    def __sub__(self,b):return self+Poly(b)*(-1)
    def __rsub__(self,b):return Poly(b)+self*(-1)
    def end(self):return sum(self.v,Q(0))
    def integral(self):return sum((a/(i+1) for i,a in enumerate(self.v)),Q(0))
    def diff(self):return Poly([i*a for i,a in enumerate(self.v) if i])
    def bern(self):
        n=len(self.v)-1
        a=[x/comb(n,j) for j,x in enumerate(self.v)]
        D=lcm(*(x.denominator for x in a))
        b=[int(x*D) for x in a]
        return [Q(sum(comb(k,j)*v for j,v in enumerate(b[:k+1])),D) for k in range(n+1)]
    def min(self):return min(self.bern())
def good(j,h):
    # For all J>j this proves x(t-u)>=x(t) for u between 0 and h.
    s=(j*h)**2
    r=1+Q(3,4)*s*(j*j-1)
    return j>0 and j-2*h>0 and 3*(j-2*h)**2>2 and r>0 and r*r>=(1+s)**3
def solve(row):
    x,h,j=map(Q,row[:3])
    assert Q('.945')<=x<1 and 0<h<=Q('.8') and good(j,h)
    assert Q(2,3)>R0/RSOI
    k,F,U=map(Poly,row[3:])
    assert k.min()>0 and F.min()>0 and U.min()>0
    z=Poly([0,1])
    g=(1+x+x*x)*k*k-(1+x)/x**2
    assert g.min()>0
    Phi=F+2*z*F.diff()
    comp=6*F.diff()+4*z*F.diff().diff()+h*h*g*F
    assert Phi.min()>0 and F.v[0]==1
    G=Poly([a/(i+1) for i,a in enumerate((F*k).v)])
    A=G.end()
    sq=U*U-F*F-h*h*z*G*G
    assert A>0 and sq.min()>=0
    # In the previous window x>=a. A preliminary bound at the instant
    # with p=0 gives J<=2. Integrating backwards gives p>=-h*(1-w)*acc.
    assert min(max(J,A0+(1-x)*D0) for J,A0,D0 in kernel())<=2
    acc=(2+2*h)**2/x**3+1
    assert (2*x*k*F-h*h*acc/4*G).min()>=0
    # Leverage in the joint thrust ball. The exact support weight increases
    # with w. After replacing the cumulative throttle, absorb its radius term.
    thrust_low=B/(Q('1.008')+Q('.032')*h)
    assert (2*U*comp+h**4*z*(1+x)*G*G*thrust_low).min()>=0
    # Substitute z=w^2 and include the remaining factor w. A degree-four
    # geometric sum is an upper bound on the reciprocal of 1+b*h*(1-w)/C.
    a=[Q(0)]*(2*len(U.v))
    a[1::2]=U.v
    S=Poly(a)
    aux=Poly([B*h/C,-B*h/C])
    inv=1-aux+aux*aux-aux*aux*aux+aux*aux*aux*aux
    numerator=(F*(k*k+1)).integral()/2 + B*(S*inv).integral()
    # The inlet on this problem has 1<=n<=1.008 by normalization.
    coeff=B*S.integral()/(1+Q('0.032')*(h+Q(1,4)))**2
    assert numerator>0 and coeff>0
    return (x,j,numerator/A,Phi.end()/(A*h*h),coeff/A)
@lru_cache(None)
def lines():
    data=json.loads(Path('past.json').read_text())
    assert len(data)>3
    return [solve(v) for v in data]
@lru_cache(None)
def bound(x,n=Q(1)):
    assert Q('.8')<=x<=1 and 1<=n<=Q('1.008')
    j=min(max(j,A+D*(1-x)-C0*(n-1)) for a,j,A,D,C0 in lines() if a<=x)
    assert j>Q('1.5')
    return (j/x)**2-2/x
if __name__=='__main__':
    print('rational support windows',len(lines()))
    for v in map(Q,['.95','.96','.97','.975','.98','.984','.99','.995','.999','1']):
        print(float(v),float(bound(v)),float(bound(v,Q('1.003'))))
