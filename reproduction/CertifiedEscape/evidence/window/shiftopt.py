from shift import *
from scipy.optimize import minimize
def run(id,dt,p=None):
    obj=Shift(id);a=1-dt/obj.T;obj.full(a,m=6,k=4,N=42)
    if p is None:
        res=minimize_scalar(obj.cost,method='bounded',bounds=(-.06,.35))
        p=np.array([res.x,0.,0.,0.,0.,0.])
    G=np.array([.04,.008,.0015,.03,.008,.0015])
    z=np.r_[p/G]
    for i in range(3):
        q=minimize(lambda x:obj.cost(*(x*G)),z,method='Nelder-Mead',options={'initial_simplex':np.vstack([z,z+np.eye(len(z))*(.2/(10**i))]),'maxiter':300,'xatol':3e-6,'fatol':5e-6})
        z=q.x
    obj.full(a,N=150)
    val=obj.cost(*(z*G))
    print(id,dt,'frac',round(a,5),'param',*(z*G).round(7),'base',round(obj.cost(*p),5),'result',round(val,6),flush=True)
    return z*G
if __name__=='__main__':
    for id,dt in [('08',.05),('08',.06),('08',.07),('10',.08),('10',.09),('12',.10),('12',.11)]:
        run(id,dt)
