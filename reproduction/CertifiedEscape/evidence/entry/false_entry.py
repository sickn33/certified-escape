"""Generate inverse dynamics Hermite knot data. Only the verifier is trusted."""
import numpy as np, json
from scipy.integrate import solve_ivp
from scipy.optimize import root
def generate(u0,x0=.99999999,N=4096,loss=3e-7,fast=False,factor=1.):
    D=140.56362666731277*6578.137
    V=np.sqrt(398600.44/D)
    b=.001888*D**2/(2028*398600.44)*(1-loss)
    c=41.0898635/V
    def rhs(t,y):
        x,u,w,n,p,q,s=y
        h=np.hypot(q,s)
        a,d=(-q/h,-s/h) if h else (-1.,0.)
        return np.array([u,w*w/x-1/x**2+b*a/n,-u*w/x+b*d/n,-b/c,
                q*(w*w/x**2-2/x**3)-s*u*w/x**2,-p+s*w/x,(-2*q*w+s*u)/x])
    def solve(Y):
        w,T=Y
        return solve_ivp(rhs,[0,T],[x0,u0,w,1.0000001+b*T/c,-1,-u0/2.64*factor,0],method='DOP853',
                     rtol=3e-14,atol=2e-16,max_step=T/(34 if fast else 200),dense_output=True)
    def res(Y):
        x,u,w,n,p,q,s=solve(Y).y[:,-1]
        return [x-1,(q*w-s*u)/np.hypot(q,s)]
    y=root(res,np.array([.5389,1.16508+u0/2.64]),tol=1e-12).x
    assert max(abs(np.array(res(y))))<3e-11
    sol=solve(y)
    x,u,w,n,*_=sol.y[:,-1]
    result=V*1000*np.sqrt(u*u+w*w-2)
    if fast:return y,result
    knots=[]
    for t in np.linspace(0,y[1],N+1):
        a=sol.sol(t)
        x,u,w=a[:3]
        du,dw=rhs(t,a)[1:3]
        knots.append(list(map(str,[x,u,du,w,dw])))
    knots[-1][0]='1'
    print(N,loss,result,flush=True)
    return dict(duration=str(y[1]),knots=knots)

def examine(u0,scale=1.,x0=.99999999,quiet=False):
    from base_field import Model,b,c
    (w,T),v=generate(u0,x0=x0,fast=True,factor=scale)
    M=Model(None); z=u0/np.hypot(w,u0)
    i=np.searchsorted(M.X,x0)-1;j=np.searchsorted(M.Z,z)-1
    mass=1.0000001+b*T/c
    a=np.array([[i,j,0,(x0-M.X[i])/M.Xd[i],(z-M.Z[j])/M.Zd[j],(mass-1)*10]])
    slack=M.point(a)[6][0]-w*w-u0*u0
    if not quiet:print('u=%+.4f w=%.6f z=%.6f T=%.7f speed=%.7f slack=%.7f'%(u0,w,z,T,v,slack),flush=True)
    return slack,v
if __name__=='__main__':
    for u in [-.04,-.08,-.10,-.125,-.15,-.175,-.20,-.22,-.24,-.26,-.28,-.30,-.32,-.34,-.36]:
        try:examine(u)
        except Exception as e:print(u,e)
