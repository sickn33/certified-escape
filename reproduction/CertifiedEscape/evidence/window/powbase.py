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
S=53
tau=P([0,1]);lam=tau**S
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
from math import isqrt, factorial
import gzip,sys
R=Q(6578137,1000)*Q(14056362666731277,10**14)
mu=Q(39860044,100)
b=Q(1888,10**6*2028)*R**2/mu
c=Q(6258262,100000)
assert c**2*mu<R*(Q(980665,100000)*4190/1000)**2
def lower(v):
    assert v>0
    return Q(isqrt(int(v.numerator)*10**36//int(v.denominator)),10**18)
@lru_cache(None)
def cardinal(n,i):
    a=P([1])
    for j in range(n+1):
        if j!=i:a=a*(tau*n-j)/(i-j)
    return a
def fit(vals):
    return sum((cardinal(len(vals)-1,i)*v for i,v in enumerate(vals)),P([0]))
def spread(l):
    return sum((lam**i*x for i,x in enumerate(l.coeffs())),P([0]))
def tensor(rows):
    return sum((tau**i*spread(fit(t)) for i,t in enumerate(zip(*rows))),P([0]))
