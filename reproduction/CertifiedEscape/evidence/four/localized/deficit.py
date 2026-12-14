"""Exact checks for concentrating the radius by its acceleration deficit.
See DESIGN.md. All numbers used to certify a bound here are rational.
"""
from pathlib import Path
from math import isqrt
from fractions import Fraction as R
from flint import fmpq as Q,fmpq_poly as P,fmpz_poly as Z
from history import B,C,good,lines,RSOI,MU
import json
if not __debug__:raise RuntimeError('Assertions required')
w=P([0,1]);zz=Z([1,1])
def rat(x):
    assert isinstance(x,(R,int))
    return Q(x.numerator,x.denominator)
def frac(x):return R(int(x.numerator),int(x.denominator))
def positive(p,n=0):
    if p==0:return True
    b=p.numer()
    if all(c>=0 for c in Z(b.coeffs()[::-1])(zz).coeffs()):return True
    return n<5 and p(0)>=0 and p(1)>=0 and positive(p(w/2),n+1) and positive(p((1+w)/2),n+1)
def strict(p):return p(0)>0 and p(1)>0 and positive(p)
def upper(x):
    D=10**14
    r=Q(isqrt(int(x.numerator)*D*D//int(x.denominator))+1,D)
    assert r>0 and r*r>x>=0
    return r
def down(x):
    D=10**15
    return R(int(x.numerator)*D//int(x.denominator),D)
def up(x):return -down(-x)
def poly(a):
    assert 1<len(a)<32 and all(type(v)==int for v in a)
    return P([Q(z,10**14) for z in a])
def prior(a):
    return min(max(j,A+D*(1-a)) for x,j,A,D,C in lines() if x<=a)
def reduced(p,n):
    assert all(p[i]==0 for i in range(n))
    return P(p.coeffs()[n:])
def calc(row,ii,jj,al,ah,debug=False):
    i,j,d,*rest=row
    assert (i,j)==(ii,jj) and type(d)==int and len(rest)==5
    assert i in [5,8,10,12] and 128<=j<224
    h=Q(d,10**12)
    assert 0<h<=Q(46,100)
    X,J,k,F,U=map(poly,rest)
    phi=w*F;phi1=phi.derivative()
    G=2*(phi*k).integral();H=reduced(G,2)
    A=G(1);df=reduced(phi1.derivative(),1)
    assert F[0]==1 and A>0 and strict(phi1) and strict(k)
    a=rat(al);d=rat(ah)
    assert Q(945,1000)<=a<d<=1
    a0=a-Q(1,10000)
    assert strict(X-a0) and positive(1-X) and X.derivative()(1)==0
    # Lower-mass information is only used as a necessary previous bound.
    Jhi=rat(prior(al));Jlo=J(1)-Q(18,10000)
    assert Jhi>Jlo and Jhi<=2 and good(frac(Jlo),frac(h))
    low=Jlo-2*h;high=Jhi+2*h
    assert 3*low**2>2 and low>0 and strict(J-low) and strict(high-J)
    assert 3*high**2*h**2<6*a0**4
    M=high**2/a**3+1
    assert positive(2*a*k*F-h*h*M*H/4)
    floor=Q(3,4)
    assert strict(F-floor)
    b=rat(B);cl=Q(6258262,100000);ch=Q(62582621,1000000)
    assert cl*cl<rat(R('41.0898635')**2*RSOI/MU)<ch*ch and 0<b<2
    mu=Q(4,1000)
    beta=b*h/cl
    assert b*b*(1+beta**2)<4*(b/(1+mu+beta)-b*beta)
    # Exact enclosures of R(w,X_0)/w and T.
    W=F*F+h*h*w*w*H*H*X*X
    V=U-Q(1,10**7)
    assert strict(V) and positive(U*U-W) and positive(W-V*V)
    nmax=1+mu+beta*(1-w);nmin=1+b*h/ch*(1-w)
    assert strict(nmin) and strict(nmax-nmin)
    Dr=Q(42,10000);Dt=Q(42,10000);eps=Q(4,1000)
    dx=X.derivative().derivative()/(h*h)
    g=dx*X**3-J*J+X
    assert strict((g+Dr*X**3)*nmax*U+b*F*X**3)
    assert strict((Dr*X**3-g)*nmin*V-b*F*X**3)
    dj=J.derivative()/h
    assert strict((dj+Dt)*nmin*V-b*h*w*H*X**2)
    assert strict((Dt-dj)*nmax*U+b*h*w*H*X**2)
    residual=F*(3*k*k*X**5-2)+df*X**3/(h*h)
    term=b*h*h*w*w*H*H*X**4
    assert strict((residual+eps*X**3)*nmax*U+term)
    assert strict((eps*X**3-residual)*nmin*V-term)
    C2=Q(17)
    assert strict(2*F*(C2-3*F*(k*k+1/a0**4))-b*h*h*w*w*H*H)
    # Weighted L2 estimate for radius deviation and cost paid by the deficit.
    Cj=2*high/a0**3
    xdelta=max(abs(X(1)-z) for z in (a,d))
    jdelta=max(abs(J(1)-z) for z in (Jlo,Jhi))
    den=1-h*h*(upper(Q(1,48))/a0+h*Cj*upper(Q(1,720))*(2+1/a0))
    assert den>0
    d0=(upper(Q(2))*xdelta+h*h*(Cj*jdelta*upper(Q(1,120))+Dr*upper(Q(1,96))+h*Cj*Dt*upper(Q(1,1440))))/den
    d1=2*h*h*upper((Q(1,48)+(h*Cj)**2/720)/floor)/den
    assert 0<C2*d1*d1<1
    cost=eps*d0+C2*d0**2+d1*d1*(eps+2*C2*d0)**2/(4*(1-C2*d1**2))
    # Bound 1/X^2 by a degree-eight geometric derivative plus a proved remainder.
    invx=sum((i+1)*(1-X)**i for i in range(9))+Q(1,10**9)
    assert positive(invx*X**2-1)
    baseline=(phi*(k*k*X**3+invx)+phi1.derivative()*(X-1)/(h*h)).integral()(1)
    def steering(m):
        u=(b*h/(ch*m))*(1-w)
        v=sum((-u)**k for k in range(9))
        assert (1+u)*v==1+u**9
        return (b*w*U*v/m).integral()(1)
    val0=steering(Q(1));val1=steering(1+mu)
    assert val0>val1>0
    Jbase=(baseline+cost+val0)/A;Jslope=(val0-val1)/(mu*A);Jradius=phi1(1)/(A*h*h)
    assert Jradius>0 and Jbase>0
    if debug:
        print(i,j,'delta',*(round(float(frac(z)),9) for z in (xdelta,jdelta,d0,d1,C2*d1**2,cost/A,Jslope,Jradius)))
    return (al,up(Jlo),up(Jbase),up(Jradius),down(Jslope))
