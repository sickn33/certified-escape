"""Geometric joins parameterized by mass. Discovery only."""
from simulate import *
def shoot(k,end,kind,loss=2.e-6,boost=.0009998):
    # end is the nominal excess mass at this join
    dt0=time[k]
    cross=kind in ('accel','real')
    accel=kind=='accel'
    eta=boost if accel else 0
    def path(seed,dense_output=False):
        w0,T=seed
        def rhs(s,y):
            X,P,W,px,pp,pw=y
            r=np.hypot(pp,pw)
            thrust=b*(1-loss)/(1+end+(b/(62.58262)*(T-s) if cross else 0))
            ur,ut=(-pp/r,-pw/r) if r else (-1.,0.)
            f=eta/(2*np.hypot(P,W));g=f*(pp*W-pw*P)/(P*P+W*W)
            return [P,(W*W-1/X)/X+thrust*ur+P*f,-P*W/X+thrust*ut+W*f,
                    px*0+pp*(W*W-2/X)/(X*X)-pw*P*W/(X*X),-px+pw*W/X-W*g,(-2*pp*W+pw*P)/X+P*g]
        sol=solve_ivp(rhs,[0,T],[x[0],0,w0,-1.,0.,0.],method='DOP853',dense_output=dense_output,rtol=4.e-14 if dense_output else 2.e-12,atol=1.e-15 if dense_output else 3.e-14)
        if dense_output:return sol.sol
        X,P,W=sol.y[:3,-1]
        return X-x[k],(P*w[k]-W*p[k])/v[k]
    seed=root(path,[w[0],dt0],tol=1.e-12)
    assert np.linalg.norm(seed.fun)<1.e-10
    T=seed.x[1]
    result=path(seed.x,True)
    X,P,W=result(T)[:3]
    rh=np.hypot(P,W)/v[k]
    assert abs(X-x[k])+abs(P-rh*p[k])+abs(W-rh*w[k])<1.6e-10
    return T,rh,result
if __name__=='__main__':
    k=2842
    for m in (0.,.04,.1):
        for kind in ('real','accel','high'):
            T,rh,out=shoot(k,m,kind)
            gain=(rh*v[k])**2-2/x[k]-startinterp(m)[route.index(k),0]
            print(kind,T,rh,gain)
