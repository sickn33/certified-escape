"""Untrusted reference generator for the radial-rest support inequality."""
from pathlib import Path
import numpy as np, json
from scipy.integrate import solve_ivp
from scipy.optimize import root
from numpy.polynomial import polynomial as poly
D=6578.137*140.56362666731277
b=.001888*D**2/(2028*398600.44)
c=41.0898635*np.sqrt(D/398600.44)
M0=1.002
def model(z,m0=M0):
    h,J=z
    def rhs(w,y):
        x,p,j,f,g,G=y
        u=b/(m0+b*h*(1-w)/c)
        k=j/x**3
        R=np.hypot(f,h*G*x)
        ar=-u*f/R if R else -u
        at=u*h*G*x/R if R else 0
        return np.array([h*p,h*((j*j/x-1)/x**2+ar),h*x*at,g,
                          -h*h*(f*(3*k*k*x*x-2/x**3)+at*h*G),2*f*k])
    return solve_ivp(rhs,[0.,1.],[1,0,J,0,1,0],method='DOP853',dense_output=True,rtol=4.e-14,atol=2.e-16,max_step=.05)
def solve(x,z,m0=M0):
    def score(y):
        r,p=model(y,m0).y[:2,-1]
        return [r-x,p]
    a=root(score,z,tol=1.e-12)
    assert np.max(abs(np.array(score(a.x))))<2.e-12
    return a.x
def fit(w,v,degree):
    a=np.polynomial.Chebyshev.fit(w,v,degree,domain=[0,1])
    return a.convert(kind=np.polynomial.Polynomial).coef
def ypoly(x,scale=10**14):return [int(round(v*scale)) for v in x]
def make(w,data):
    r,p,j,f,df,G=data.T
    assert np.max(abs(p[[0,-1]]))<2.e-8
    # Fit values, then impose the four exact endpoint identities.
    k=j/r**3
    a=ypoly(fit(w,r,14))
    a[:2]=[10**14,0]
    # The change of the cubic term cancels the last derivative, to one
    # unit. Use a linear combination of w^2 and w^3 to do it exactly.
    err=sum(i*x for i,x in enumerate(a))
    a[2]+=err;a[3]-=err
    assert sum(i*x for i,x in enumerate(a))==0
    q=ypoly(fit(w,j,14));q[1]=0
    u=ypoly(fit(w,k,14))
    v=ypoly(fit(w,f,15))[1:]
    v[:2]=[10**14,0]
    return a,q,u,v
def propose(t,j,x,z,mp=M0):
    y=solve(x,z,mp);sol=model(y,mp)
    w=(1-np.cos(np.linspace(0,np.pi,65)))*.5
    return pack(t,j,y[0],w,sol.sol(w).T)
def pack(t,j,h,w,values):
    a,q,k,F=make(w,values)
    X=np.array(a)/1.e14
    f=np.array(F)/1.e14
    G=2*poly.polyint(np.r_[0,poly.polymul(f,np.array(k)/1.e14)])[2:]
    U=np.hypot(poly.polyval(w,f),h*w*poly.polyval(w,G)*poly.polyval(w,X))
    u=ypoly(fit(w,U,17));u[0]+=5000
    return [int(t),int(j),int(round(h*10**12)),a,q,k,F,u]
if __name__=='__main__':
    from sections import settings
    for t,j in [(12,175),(10,173),(8,171),(5,167)]:
        ref=json.loads(Path('path/results/arc%02d.json'%t).read_text())['segments'][0]
        x=np.sqrt(1-2*float(settings(t)['L'])*(j+.5)/256)
        row=propose(t,j,x,[float(ref['duration']),float(ref['knots'][0][3])])
        Path('tmp/%02d.json'%t).write_text(json.dumps(row))
        print(t,j,row[2]*1.e-12,[round(sum(v)*1.e-14,10) for v in row[3:]],flush=True)
