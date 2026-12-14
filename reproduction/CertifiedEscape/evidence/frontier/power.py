"""Independent power-basis proof over the unit time and parameter square.
Use endpoint Taylor conditions, then a rational change of basis in two variables.
"""
from flint import fmpq as Q,fmpq_poly as P,fmpz_mat as Mat
from fractions import Fraction
from math import comb,lcm
from functools import lru_cache
import json
from pathlib import Path
if not __debug__:raise RuntimeError('No optimized mode')
def rat(x):
    q=Fraction(x)
    return Q(q.numerator,q.denominator)
S=37
tau=P([0,1]);lam=tau**S
# Recover the coefficients a+bL+cL^2 from samples at 0,1/2,1.
def blend(A):
    a,d,e=A
    return P([a])+(4*d-e-3*a)*lam+(2*a-4*d+2*e)*lam**2
def interp(L):
    return sum((tau**i*blend(A) for i,A in enumerate(zip(*L))),P([0]))
def one_piece(a,b,h):
    r,u,s,w,v=a;R,U,B,W,V=b
    p=h*u;q=s*h*h/2
    dx=R-r-p-q;dy=U*h-p-2*q;dd=B*h*h-2*q
    x=[r,p,q,10*dx-4*dy+dd/2,-15*dx+7*dy-dd,6*dx-3*dy+dd/2]
    t=[w,h*v,3*(W-w)-h*(2*v+V),2*(w-W)+h*(V+v)]
    # Independently impose all ten endpoint conditions on the polynomial coefficients.
    for j,L in enumerate((x,t)):
        for k in range(3-j):
            goal=b[k+3*j]*h**k
            assert k<3 and sum((1,1,2)[k]*comb(i,k)*d for i,d in enumerate(L))==goal
            assert L[k]*(1,1,2)[k]==a[k+3*j]*h**k
    return x,t
@lru_cache(None)
def convert(n):
    D=lcm(*(comb(n,j) for j in range(n+1)))
    return Mat([[comb(i,j)*(D//comb(n,j)) if j<=i else 0 for j in range(n+1)] for i in range(n+1)])
def certify(p,n,d):
    assert 0<=n<S and p.degree()<=S*d+n and p.denom()>0
    v=p.numer().coeffs()
    v+= [0]*(S*(d+1)-len(v))
    assert not any(any(v[S*j+n+1:S*j+S]) for j in range(d+1))
    A=Mat([v[S*j:S*j+n+1] for j in range(d+1)])
    C=convert(d)*A*convert(n).transpose()
    assert min(C.entries())>0
def check(data):
    N=2048
    assert data['n']==N and data['top']==4451 and len(data['refs'])==3
    r=[[[rat(z) for z in v] for v in a['knots']] for a in data['refs']]
    h=[rat(a['duration'])/N for a in data['refs']]
    assert all(len(a)==N+1 and all(len(row)==5 for row in a) and a[0][0]==rat('.99999999') and not a[0][1] and a[-1][0]==1 for a in r)
    R=rat('140.56362666731277')*rat('6578.137')
    mu=Q(39860044,100)
    b=Q(1888,10**6*2028)*R**2/mu
    c=Q(6258262,100000)
    assert c*c*mu < R*(Q(980665,100000)*4190/1000)**2
    H=blend(h);m=Q(4451,1000000)*lam
    certify(H*N-1,0,2);certify(rat('1.17')-H*N,0,2)
    W0=blend([a[0][3] for a in r])
    certify(W0-Q(53,100),0,2);certify(Q(54,100)-W0,0,2)
    lower=Q(1729774,1000)-991*m+650*m**2
    v=blend([a[-1][1]*dt for a,dt in zip(r,h)])
    y=blend([a[-1][3] for a in r])
    certify(v,0,2);certify(lower,0,2)
    certify((v*v+H*H*(y*y-2))*mu*10**6-H*H*R*lower**2,0,12)
    total=0
    for i in range(N):
        pieces=[one_piece(a[i],a[i+1],step) for a,step in zip(r,h)]
        xrows,wrows=zip(*pieces)
        def drv(A):return [[(j+1)*v for j,v in enumerate(row[1:])] for row in A]
        x=interp(xrows);p=interp(drv(xrows));a=interp(drv(drv(xrows)))
        w=interp(wrows);dw=interp(drv(wrows))
        certify(x-Q(6378137,1000)/R,5,2)
        certify(1-x,5,2) if i<N-1 else certify(p,4,2)
        certify(w,3,2)
        cap=Q(10000001,10**7)+m+(N-i-tau)*H*(b/c)
        A=x*x*a-(x*w*w-1)*H*H
        B=x*H*(x*dw+p*w)
        test=b*b*(H*x)**4-cap**2*(A**2+B**2)
        certify(test,28,24);total+=29*25
    return total
if __name__=='__main__':print('POWER_PASS',check(json.loads(Path('family.json').read_text())))
