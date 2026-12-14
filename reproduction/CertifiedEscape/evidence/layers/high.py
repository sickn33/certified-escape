"""Generate auxiliary fixed-thrust characteristics ending on a reference section."""
from numeric import *
from scipy.optimize import root
def runner(A,w0,T,dense=False):
    def ode(t,y):
        x1,u,v,P,Q,S=y
        av=A(t) if callable(A) else A
        r=np.sqrt(Q*Q+S*S)
        return [u,v*v/x1-1/x1**2-av*(Q/r if r>0 else 1), -u*v/x1-av*(S/r if r>0 else 0),
              Q*(v*v-2/x1)/(x1*x1)-S*u*v/(x1*x1), -P+S*v/x1,(S*u-2*Q*v)/x1]
    result=solve_ivp(ode,[0,T],[x[0],0,w0,-1.,0.,0.],method='DOP853',dense_output=dense,rtol=1.e-12 if dense else 5.e-11,atol=2.e-14 if dense else 1.e-12)
    if dense:return result.sol
    assert result.success
    return result.y[:3,-1]
def boundary(k,A,init=None,steps=1):
    if init is None:init=[w[0],time[k]]
    for t0 in np.linspace(1/steps,1.,steps):
        cur=A if t0==1. else lambda t: t0*A+(1-t0)*b/(1.0000001+b*(time[-1]-t)/c)
        def fun(args):
            out=runner(cur,*args)
            return [out[0]-x[k],(out[1]*w[k]-out[2]*p[k])/v[k]]
        res=root(fun,init,tol=2.e-11)
        init=res.x
        assert np.linalg.norm(res.fun)<1.e-9,(k,init,res.fun)
    state=runner(A,*init)
    rho=np.linalg.norm(state[1:])/v[k]
    return init,rho
if __name__=='__main__':
    y,s=arc(.544**2-2/x[0],.527**2-2/x[0]);print("anchor",V*np.sqrt(y[0,-1]))
    for k in [1300,1900,2300,2600,2800,3000,3200,3400,3600]:
        (w0,t0),rho=boundary(k,b/(1+h),None,2)
        e=(rho*v[k])**2-2/x[k]
        ys,ds=arc(y[0,k],e,k)
        print(k,round(w0,7),round(t0,7),round(rho,7),'gain',round(e-y[1,k],6),'safety',np.round(ds.min(1),5),'ceiling',round(V*np.sqrt(ys[0,-1]),6),flush=True)
