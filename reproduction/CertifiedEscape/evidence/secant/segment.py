from high import *
from scipy.optimize import root
def dry(k,n=1,fac=1):
    def fun(args,show=False):
        w0,T=args
        A=lambda t:b*fac/(n+b*(T-t)/c)
        if show:return runner(A,w0,T,True)
        out=runner(A,w0,T)
        return [out[0]-x[k],(out[1]*w[k]-out[2]*p[k])/v[k]]
    sol=root(fun,[w[0],time[k]],tol=1.e-11)
    assert np.linalg.norm(sol.fun)<2.e-10
    f=fun(sol.x,True)
    rho=np.linalg.norm(f(sol.x[1])[1:3])/v[k]
    return sol.x,rho,f
if __name__=="__main__":
 for k in [2200,2400,2600,2800,2842,2900,3000,3050,3100,3150,3200,3300]:
    (w0,t0),r0,_=dry(k)
    (w1,t1),r1=boundary(k,b/(1+h))
    y0=(r0*v[k])**2-2/x[k];y1=(r1*v[k])**2-2/x[k]
    vals,ds=arc(y0,y1,k)
    print(k,z[k].round(5),round(r0,8),round(r1,8),round(y0-y1,5),'ceiling',round(V*np.sqrt(vals[0,-1]),6),flush=True)
