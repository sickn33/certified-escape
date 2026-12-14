"""Numerical proposal for the representation lower bound. Never trusted by the checker."""
import sys
from fractions import Fraction
from segment import *
from scipy.interpolate import BPoly
from pathlib import Path
from math import sqrt
route=[2842,2980,3080,3180,3300,3460,3720]
xA=x[0]; beta=.9999991
hi=1.100001
B1=b/hi
gamma=b/(.2*62.58262)
Klaunch=1792
K=len(x)-1
index=route[0]
# Interpolation of reference data is used for discovery only.
X=BPoly.from_derivatives(time,np.column_stack([x,p,f]))
W=BPoly.from_derivatives(time,np.column_stack([w,g]))
DX=X.derivative();DDX=DX.derivative();DW=W.derivative()
def fmt(a):return f'{float(a):.18f}'
def aux(k,low,finish=None):
    global B1
    beta=.9999991 if low else .999994
    Klaunch=1792 if low else 1536
    powered=low or last_interval
    nfinal=1. if low else (hi+(b*(time[finish]-time[k])/(.85*62.58262)+.0000001 if last_interval else 0))
    if not low:B1=b/nfinal
    if powered:
        seed,_,_=dry(k,n=nfinal,fac=beta)
    else:
        seed,_=boundary(k,beta*B1)
    def shoot(seed,full=False):
        w0,T=seed
        accel=(lambda t:beta*b/(nfinal+b*(T-t)/62.58262)) if powered else beta*B1
        sol=runner(accel,w0,T,True)
        Xk,Pk,Wk=sol(T)[:3]
        if full:return sol,accel,np.hypot(Pk,Wk)/v[k]
        return [Xk-x[k],(Pk*w[k]-Wk*p[k])/v[k]]
    res=root(shoot,seed,tol=3.e-13)
    assert np.linalg.norm(res.fun)<2.e-12
    w0,T=res.x
    curve,force,rho=shoot(res.x,True)
    time0=np.linspace(0,T,Klaunch+1)
    X0,p0,w0,P0,Q0,S0=curve(time0)
    mag=np.hypot(Q0,S0)
    mag[0]=1;Q0[0]=1
    acc=force(time0) if powered else force
    f0=w0*w0/X0-1/X0**2-acc*Q0/mag;g0=-p0*w0/X0-acc*S0/mag
    pts=[[fmt(q) for q in row] for row in np.array([X0,p0,f0,w0,g0]).T]
    pts[0][0]=data["knots"][0][0];pts[0][1]='0'
    pts[-1][0]=data['knots'][k][0]
    for j in (1,3):pts[-1][j]=str(Fraction(fmt(rho))*Fraction(data['knots'][k][j]))
    return dict(duration=fmt(T),knots=pts),float(fmt(rho))
def step(t,y,vector=False):
    xx=X(t);pp=DX(t);ff=DDX(t);ww=W(t);gg=DW(t)
    v2=pp*pp+ww*ww
    scale=y*y
    per=scale*(ww*ff-pp*gg-ww*v2/xx)+ww/xx**2
    acc=beta*np.array([B1 if first_interval else b,B1])
    if vector:acc=acc[:,None]
    along=np.sqrt(acc*acc*v2-per*per)
    if not first_interval:along[0]-=gamma*(scale[0]-scale[1])*v2/y[0]
    return (along-pp/xx**2-scale*(pp*ff+ww*gg))/(v2*y)
def create(low,high,save):
    global hi,gamma,first_interval,last_interval,route,Klaunch
    Klaunch=1792
    first_interval=low==0
    last_interval=high<0
    hi=1+(high if high>0 else low)/1000000
    gamma=0 if first_interval else b/(2*(low/1000000)*62.58262)
    route=[2842] if first_interval else [2842,2980,3080,3180,3300,3460,3720]
    initial,y=aux(index,True)
    stages=[]
    for i,k in enumerate(route):
        end=(route+[K])[i+1]
        reset,q=aux(k,False,end)
        if first_interval:
            assert y>q
            y=q
        tt=time[k:end+1]
        eq=solve_ivp(step,(tt[0],tt[-1]),[y,q],rtol=3e-13,atol=2e-15,method='DOP853',t_eval=tt,max_step=(tt[-1]-tt[0])/35)
        assert eq.success
        ds=step(tt,eq.y,True)
        knots=[[fmt(a),fmt(b1),fmt(c1),fmt(d1)] for a,b1,c1,d1 in zip(eq.y[0],ds[0],eq.y[1],ds[1])]
        assert eq.y[0,0]==y and eq.y[1,0]==q
        y=eq.y[0,-1]
        stages.append(dict(k=k,high=reset,scales=knots))

    energy=y*y*v[-1]**2-2
    print(low,high,V*np.sqrt(energy),flush=True)
    obj=dict(launch=initial,stages=stages)
    import gzip
    if save:Path(save).write_bytes(gzip.compress((json.dumps(obj,separators=(',',':'))+'\n').encode(),compresslevel=3,mtime=0))
    return obj
if __name__=="__main__":
    create(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
