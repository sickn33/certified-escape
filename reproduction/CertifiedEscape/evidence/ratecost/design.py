"""Propose a strict-rate test path. This is not a physical trajectory. Only the verifier is trusted."""
import numpy as np, json
from scipy.integrate import solve_ivp
from scipy.optimize import root
def generate(N=4096,loss=3e-7,eta=.000999999):
    D=140.56362666731277*6578.137
    V=np.sqrt(398600.44/D)
    b=.001888*D**2/(2028*398600.44)*(1-loss)
    c=41.0898635/V
    def rhs(t,y):
        x,u,w,n,p,q,s=y
        h=np.hypot(q,s)
        a,d=(-q/h,-s/h) if h else (-1.,0.)
        V2=u*u+w*w
        f=eta/(2*np.sqrt(V2))
        tpart=f*(q*w-s*u)/V2
        return np.array([u,w*w/x-1/x**2+b*a/n+f*u,-u*w/x+b*d/n+f*w,-b/c,
                q*(w*w/x**2-2/x**3)-s*u*w/x**2,-p+s*w/x-w*tpart,(-2*q*w+s*u)/x+u*tpart])
    def solve(Y):
        w,T=Y
        return solve_ivp(rhs,[0,T],[.99999999,0,w,1.0000001+b*T/c,-1,0,0],method='DOP853',
                     rtol=3e-14,atol=2e-16,max_step=T/200,dense_output=True)
    def res(Y):
        x,u,w,n,p,q,s=solve(Y).y[:,-1]
        return [x-1,(q*w-s*u)/np.hypot(q,s)]
    y=root(res,np.loadtxt('shoot_seed.txt')[:2],tol=1e-12).x
    assert max(abs(np.array(res(y))))<1e-12
    sol=solve(y)
    knots=[]
    for t in np.linspace(0,y[1],N+1):
        a=sol.sol(t)
        x,u,w=a[:3]
        du,dw=rhs(t,a)[1:3]
        knots.append(list(map(str,[x,u,du,w,dw])))
    knots[-1][0]='1'
    print(N,loss,V*1000*np.sqrt(u*u+w*w-2),flush=True)
    return dict(duration=str(y[1]),knots=knots)
if __name__=='__main__':
    with open('strict.json','w') as f:json.dump(generate(),f)
