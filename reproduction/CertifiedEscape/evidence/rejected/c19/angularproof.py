"""Exact bivariate polynomial and rational inequalities for the angular comparison member."""
from fractions import Fraction as R
from math import comb,lcm
from grid import DIGEST,RSOI,MU
import json,hashlib
from pathlib import Path
assert __debug__
class P:
    def __init__(self,a):
        self.v=a.v if isinstance(a,P) else a if isinstance(a,dict) else {(0,0):R(a)}
    def __add__(self,other):
        r=self.v.copy()
        for k,b in P(other).v.items():r[k]=r.get(k,0)+b
        return P({k:b for k,b in r.items() if b})
    __radd__=__add__
    def __neg__(self):return self*(-1)
    def __sub__(self,other):return self+(-P(other))
    def __rsub__(self,other):return P(other)+(-self)
    def __mul__(self,other):
        d={}
        for (i,j),a in self.v.items():
            for (p,q),b in P(other).v.items():
                k=(i+p,j+q);d[k]=d.get(k,0)+a*b
        return P({k:v for k,v in d.items() if v})
    __rmul__=__mul__
    def deriv(self,k):
        d={}
        for (i,j),v in self.v.items():
            n=(i,j)[k]
            if n:d[i-(k==0),j-(k==1)]=v*n
        return P(d)
    def ordinates(self):
        # t in [0,1/2], Q in [0,1]. Convert power coefficients to tensor Bernstein form.
        m=max(i for i,j in self.v);n=max(j for i,j in self.v)
        p={(i,j):a/(2**i*comb(m,i)*comb(n,j)) for (i,j),a in self.v.items()}
        scale=lcm(*(a.denominator for a in p.values()))
        z=[(i,j,int(v*scale)) for (i,j),v in p.items()]
        return [[sum(v*comb(k,i)*comb(l,j) for i,j,v in z if i<=k and j<=l) for l in range(n+1)] for k in range(m+1)]
def halves(v):
    # de Casteljau at 1/2 with a common positive 2^degree factor.
    l=[];r=[]
    while v:
        l.append(v[0]<<(len(v)-1));r.append(v[-1]<<(len(v)-1))
        v=[a+b for a,b in zip(v,v[1:])]
    return l,r[::-1]
def nonnegative(tab,depth=0):
    if all(min(row)>=0 for row in tab):return 1
    assert depth<32 and min(tab[i][j] for i in [0,-1] for j in [0,-1])>=0
    # Subdivide the last index, then transpose so the other coordinate splits next.
    s=[halves(row) for row in tab]
    return sum(nonnegative(list(zip(*(u[k] for u in s))),depth+1) for k in (0,1))
def polynomial():
    t=P({(1,0):R(1)});q=P({(0,1):R(1)});y=1-t
    K=R('.16')+q*(R('.07')+R('.17')*t+R('.34')*t*t+R('.015')*q)
    u=2*t;u2=u*u;u4=u2*u2;u6=u2*u4;q2=q*q;q4=q2*q2
    K=K+R(1,100)*(q4*q2*q)*(35*u*q+(12*u4+110*u6)*(1-q))
    # Positive Bernstein increments, stored in millionths. The rational
    # expansion is independent of the expression used for MPFR evaluation.
    for i,j,k,h,w in [(1, 0, 9, 5, 11409), (1, 1, 8, 5, 13268), (1, 7, 2, 5, 4948), (1, 8, 1, 5, 58835), (2, 5, 4, 4, 4288), (3, 1, 8, 3, 13749), (3, 2, 7, 3, 1866), (4, 9, 0, 2, 106517), (5, 8, 1, 1, 138618), (5, 9, 0, 1, 142233), (6, 8, 1, 0, 78872)]:
        assert w>0
        term=P(R(w*comb(i+h,i)*comb(j+k,j),10**6))
        for f,n in zip([u,q,1-q,1-u],[i,j,k,h]):
            for a in range(n):term=term*f
        K=K+term
    return K
def check_polynomial():
    t=P({(1,0):R(1)});q=P({(0,1):R(1)});y=1-t
    K=polynomial()
    Kt=K.deriv(0);Kq=K.deriv(1)
    B=1+t*y*((1-2*q)*K+q*(1-q)*Kq)
    V=(1-q)*(1-t*y*K*q)
    g=1-(1-q)*(2*K+t*(1-t*t)*Kt+2*t*t*q*Kq)+2*t*t*q*K
    phi=(2*y+V)*g*(4*(1-t*t)+t*q*g)-8*y*(1-t*t)*B*B
    C=(1-2*q)*K+q*(1-q)*Kq
    return [nonnegative(a.ordinates()) for a in [g,phi,R('.78')-K,C+R('.79'),R('.21')-C]]
def constants():
    assert hashlib.sha256(Path('best.json').read_bytes()).hexdigest()==DIGEST
    d=json.loads(Path('best.json').read_text())
    L=R(1000003,1000000);eps=R(1,1250);alpha=R(59,4000);m=R(5,3)
    b=R('.001888')*RSOI**2/(2028*MU)
    c2=R('41.0898635')**2*RSOI/MU;h=R(d['span'])
    assert h>=R('.1') and 0<min(d['x']) and R(max(d['x']))<L and L>1
    a=b/(1+h)+eps-alpha/2
    assert a>R('1.8') and (b+eps)*L**2<2
    assert 2*a-alpha/2>2*eps
    assert R('.16')+R('.07')+R('.17')/2+R('.34')/4+R('.015')==R('.415')
    assert R('.16')+R('.16')**2/(4*R('.165'))<R('.21')
    assert R('.21')*2+R('.21')**2<1 and R('.75')*(1+R('.21')/4)**2<1
    assert 3-R('1.5')*R('.415')>(1+R('.21')/4)**2
    assert 3+R(1,8)*R(1,9)<R('3.014')
    n0=1+h*(1-1/m)
    h2=b/(n0*n0)-alpha*m/(2*h)
    assert h2>0 and b*b/c2*h2**2*(2*L**3/3)>(alpha*R('3.014'))**2
    assert (alpha*R('3.014')*m/h)**2>4*b**4/c2*(2*L**3/3)
    assert (2*eps)**2>R('.001')**2*(1+R(8,3)/(L**2*a))
    return L,a,eps
if __name__=='__main__':print('rational checks',*map(float,constants()),'Bernstein subboxes',*check_polynomial())
