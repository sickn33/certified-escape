"""Discover a local angular estimate for a continuum of terminal masses. No LP result is trusted."""
from base_field import *
from scipy.optimize import linprog
import sys
xs=12;zs=11;end=18
rowcount=(18-xs+1)*(end-zs+1)
def samples(M,grid=6,more=None):
    sub=np.linspace(0,1,grid)
    pts=np.array(list(product(range(xs,18),range(zs,end),[0],sub,sub,[0,.00246,.01,.03,.06,.060001,.1,.18,.3,.5])))
    if more is not None:pts=np.vstack([pts,more])
    return pts
def basis_patch(M,pts):
    i,j,k=pts[:,:3].astype(int).T
    l,r,d=pts[:,3:].T
    f=np.minimum(1+8*d,np.maximum(0,1.48*(.5-d)/.44))
    fd=np.where(d<=.06,80.,-14.8/.44)
    ix=(i-xs)*(end-zs+1)+(j-zs)
    I=ix[:,None]+np.array([0,1,end-zs+1,end-zs+2])
    def co(u,v):
        return np.stack([u[0]*v[0],u[0]*v[1],u[1]*v[0],u[1]*v[1]],1)
    def H(z):
        return sp.csr_matrix((z.ravel(),I.ravel(),np.arange(0,len(z)*4+1,4)),shape=(len(z),rowcount))
    q=co((1-l,l),(1-r,r))
    return H(q*f[:,None]),H(co((-1,1),(1-r,r))*(f/M.Xd[i])[:,None]),H(co((1-l,l),(-1,1))*(f/M.Zd[j])[:,None]),H(q*fd[:,None])
def evals(M,pts,phi,delta=0.00025):
    x,z,W,wx,wz,wn,Y,inv=M.point(pts)[:8]
    L,Lx,Lz,Ln=basis_patch(M,pts)
    W=W-L@phi;wx=wx-Lx@phi;wz=wz-Lz@phi;wn=wn-Ln@phi;Y=W+2/x
    assert min(Y)>1
    sn=1-z*z;alpha=1/x-1/(x*x*Y);D=-z*wx-sn*wz*alpha
    norm=np.sqrt(4+sn*(wz/Y)**2)
    a=b*inv/(1-delta*inv);bulk=b/(c*np.sqrt(Y))
    power=D+a*norm+bulk*wn
    def V(d):return d[:,None]
    coast=Lx.multiply(V(z))+Lz.multiply(V(sn*alpha))+L.multiply(V(sn*wz/(x*x*Y**2)))
    dY=a*sn*wz*wz/(norm*Y**3)+.5*bulk*wn/Y
    dz=-a*sn*wz/(norm*Y**2)
    jac=coast+L.multiply(V(dY))+Lz.multiply(V(dz))-Ln.multiply(V(bulk))
    return power,jac,coast,D
def run(tag,cap=.05,safety=.003,grid=6,rounds=5):
    M=Model(tag);pts=samples(M,grid)
    r=np.zeros(rowcount)
    l,u=18-xs+1,end-zs+1
    cvar=np.array([((260 if j==14 else 85 if j==13 else 25 if j in (15,16) else 5)) if i==18 else -.002 for i in range(xs,19) for j in range(zs,end+1)])
    boxes=[(0,0) if i==xs or j in (zs,end) else (0,cap) for i in range(xs,19) for j in range(zs,end+1)]
    for iteration in range(rounds):
        v,j,_,g=evals(M,pts,r)
        v0=evals(M,pts,0*r)[0]
        goal=np.maximum(-safety,v0*.72)
        assert np.all(v0<0)
        use=v>-.65
        res=linprog(-cvar,A_ub=j.tocsr()[use],b_ub=(goal-v+j@r)[use],bounds=boxes,method='highs',options={'threads':1})
        assert res.success,res.message
        r=res.x
        t=samples(M,12)
        v,j,_,g=evals(M,t,r)
        ids=np.argpartition(-(v-np.maximum(-safety,evals(M,t,0*r)[0]*.72)),220)[:220]
        pts=np.vstack([pts,t[ids]])
        print(iteration,round(v.max(),7),round(g.max(),7),t[np.argmax(v)],r.reshape(l,u)[-1].round(5),flush=True)
    data=dict(tag=tag,scale=10**6,values=np.rint(r.reshape(l,u)*1e6).astype(int).tolist())
    Path('tmp/'+tag+'.patch').write_text(json.dumps(data,indent=1)+'\n')
    print(np.round(r.reshape(l,u),5))
if __name__=='__main__':run(sys.argv[1],*map(float,sys.argv[2:4]))
