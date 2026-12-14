"""Exploration only. The verifier will use exact rational polynomial data."""
import numpy as np
from scipy.optimize import minimize
from numpy.polynomial import polynomial as G
from functools import lru_cache
import sys,math
from inlet import *
R=6578.137*140.56362666731277
b=.001888*R**2/(2028*398600.44)
c=41.0898635*np.sqrt(R/398600.44)
r,w=np.polynomial.legendre.leggauss(32)
r=(1+r)/2;w=w/2
def shape(h,k0,k1,k2,xmin):
    k=np.array([k0,0,k1,0,k2])
    g0=(1+xmin+xmin**2);g1=(1+xmin)/(xmin*xmin)
    g=g0*G.polymul(k,k);g[0]-=g1
    # Series for phi''+g*phi=0.
    p=np.zeros(21);p[1]=1.
    for i in range(1,19,2):
        j=min(i+1,len(g))
        p[i+2]=-np.dot(g[:j],p[i::-1][:j])/((i+1)*(i+2))
    t=r*h
    phi=G.polyval(t,p)
    prime=G.polyval(h,G.polyder(p))
    v=G.polyval(t,k)
    gamma=2*G.polyval(t,G.polyint(G.polymul(k,p)))
    return t,phi,prime,v,gamma
def estimate(z,x,n=1,control=False,full=False):
    h,k0,A,B=z
    k1=A/h**2;k2=B/h**4
    t,phi,prime,v,gamma=shape(h,k0,k1,k2,x)
    acc=b/(n+b*(h-t)/c)
    d=np.sqrt(phi**2+gamma**2)
    a=h*np.dot(phi*2*v,w)
    j=((1-x)*prime+h*np.dot(phi*(v*v+1)+acc*d,w))/a
    if full:return j,prime,(j/x)**2-2/x, v.min(),v.max(),h
    return j
def design(x):
    j=math.sqrt(float(energy(Q(x)))*x*x+2*x)
    ini=[min(.49,1.15*(1-x)**.25),1.55,.29,-.01]
    sol=minimize(estimate,ini,args=(x,),method='L-BFGS-B',bounds=[(.05,.71),(1.2,1.8),(.002,1.5),(-1.3,1.)],options={'ftol':1.e-14,'gtol':1.e-10,'maxiter':160})
    J,p,E,m,M,h=estimate(sol.x,x,full=True)
    margin=2*J*J-J*J-1-4*((1+(J*h)**2)**1.5-1)/(3*(J*h)**2)
    return [x,*sol.x,j,J,E,p,m,M,J-2*h-.82,margin]
if __name__=='__main__':
    rows=[design(float(x)) for x in [.9,.92,.94,.95,.96,.97,.973,.975,.98,.982,.984,.986,.99,.995,.998,.999,.9999]]
    for r0 in rows:print(*(round(float(m),6) for m in r0))
