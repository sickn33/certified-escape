"""Untrusted support search for a window ending at radial rest. The proof uses
only exact data. Integral collocation and complex-step gradients are for proposals."""
from pathlib import Path
import numpy as np,json
from numpy.polynomial import legendre as leg
from fractions import Fraction as Q
from scipy.optimize import minimize
B=.001888*(6578.137*140.56362666731277)**2/(2028*398600.44)
C=41.0898635*np.sqrt((6578.137*140.56362666731277)/398600.44)
N=24
v,g=leg.leggauss(N)
w=(1+v)/2;g=g/2;z=w*w
M=leg.legvander(v,N-1)
def bases(d):
    b=leg.Legendre.basis(d).integ(lbnd=-1)
    return b(v)/2
I=np.array([bases(i) for i in range(N)]).T@np.linalg.inv(M)
J=(w[:,None]-w[None,:])*I
def loss(theta,x,lower,mass):
    h=theta[:,0:1]
    k=theta[:,1:]@np.vstack([z**i for i in range(theta.shape[1]-1)])
    D=h*h*((1+lower+lower**2)*k*k-(1+lower)/lower**2)
    beta=B*h**4*(1+lower)/2/(1.008+.032*h)
    phi=np.broadcast_to(w,D.shape)
    for it in range(13):
        G=(2*k*phi)@I.T
        R=np.sqrt(phi*phi+(h*G)**2)
        f=D*phi+beta*G*G/R
        phi=w-f@J.T
    assert np.max(abs(f@J.T+phi-w))<1e-8
    prime=(1-f@g)
    radial=prime*(1-x)/h[:,0]**2
    thrust=B/(mass+B*h*(1-w)/C)
    return (radial+(phi*(k*k+1)+thrust*R)@g)/((2*phi*k)@g)
def proposal(x,lower,mass,initial):
    n=len(initial)
    def cost(u):
        candidates=np.vstack([u,u[None,:]+1.e-23j*np.eye(n)])
        values=loss(candidates,x,lower,mass)
        return values[0].real,values[1:].imag/1.e-23
    fit=minimize(cost,np.array(initial),jac=True,method='L-BFGS-B',bounds=[(.12,.515),(1.2,1.8),(.002,1.5),(-1.3,1.)]+[(-1,1)]*(n-4),options={'ftol':1.e-15,'gtol':1.e-11,'maxiter':160})
    return fit.fun,fit.x
def initial(x):
    tab=json.load(open('past.json'))
    row=max((r for r in tab if float(Q(r[0]))<=x), key=lambda r:Q(r[0]))
    return [float(Q(row[1]))]+list(map(float,map(Q,row[3])))
if __name__=='__main__':
    for i in [5,8,10,12]:
        knot=json.load(open(f'tmp/flight/arc{i:02d}.json'))['segments'][1]['knots'][0]
        x,_,_,w0,_=map(float,knot)
        mass=1+B*i/100/C
        ini=initial(x)
        l=round(x-.0002,5)
        score,sol=proposal(x,l,mass,ini)
        s2,q=proposal(x,l,mass,ini+[0.,0.])
        for a,p in ((score,sol),(s2,q)):
            print(i, 'x',round(x,6),'ideal_deviation',round((a*a/x**2-w0*w0)*(6578.137*140.56362666731277/398600.44)**-1*500/(1.025 if i==12 else .9),6),'control',p.round(5))

