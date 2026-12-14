"""Constrained training. Solve linearized weight steps on GPU-mined cuts."""
exec(open('descent25.py').read().split('opt=t.optim.Adam')[0])
from scipy.optimize import linprog
from torch.nn.utils import parameters_to_vector,vector_to_parameters
from torch.func import jacfwd
def eval_vec(w,L,trace=False):
    x,z,s,W,wx,wz,wn,d=L.T
    A=w[:24].reshape(8,3); B2=w[32:96].reshape(8,8)
    u=t.tanh(L[:,:3]@A.T+w[24:32])
    v=t.tanh(u@B2.T+w[96:104])
    out=W+v@w[104:112]+w[112]
    if trace:return out
    p,q,r=(((((1-v*v)*w[104:112])@B2)*(1-u*u))@A).T
    Y=out+2/x
    Zp=wz+q;sn=1-z*z
    D=-z*(wx+p)-Zp*sn*(1/x-1/(x*x*Y))
    force=B*((1-s)/(1-.95*s)*t.sqrt(4+sn*(Zp/Y)**2)+(t.where(d<1,wn,t.where(d==1,wn.clamp(min=0),0.))+20*(1-s)**2*r)/(C*t.sqrt(Y)))
    return t.maximum(D,D+force)
def unique(L,score,k,eps):
    sel=score.topk(min(k*10,len(L))).indices
    a=L[sel,:3].cpu().numpy()
    _,ix=np.unique(np.round(a/eps),axis=0,return_index=True)
    return sel[np.sort(ix)[:k]]
w=parameters_to_vector(net.parameters()).detach().clone()
def shell():
    parts=[trace_cuts()]
    for x in [.999999,1.000001]:
        j,v,d=terminal.T
        parts.append(field(t.stack([17*ones,j,ones*(x-X[17])/(X[18]-X[17]),v,d],1)))
    return t.cat(parts)
T=shell()
assert (eval_vec(w,anchor)-residual(net,anchor).detach()).abs().max()<1e-10
target=eval_vec(w,T,True).max().item()-step
scale=tensor([1.]*104+[.01]*9)
radius=.002
fixed=field(t.cat([P,tensor(np.loadtxt('a31.dense')[:,:5]),tensor(np.loadtxt('a31.csv',delimiter=',')[:,:5]),tensor(np.loadtxt('a27.dense')[:,:5]),tensor(np.loadtxt('a27.csv',delimiter=',')[:,:5])]))
def mine_full(w):
    # Independent cuts for every cell and every mass slice, with one-sided edges.
    cuts=[]
    for i in range(0,18,3):
        q=t.cartesian_prod(tensor(range(i,i+3)),tensor(range(20)),tensor([0,.02,.08,.15,.22,.3,.38,.48,.6,.75,.9,1,1.15,1.5,2]),tensor(np.linspace(0,1,15)),tensor(np.linspace(0,1,15)))[:,[0,1,3,4,2]]
        L=field(q)
        rr=eval_vec(w,L).reshape(-1,225)
        cuts.append(q.reshape(-1,225,5)[t.arange(len(rr),device=device),rr.argmax(1)])
    q=t.cat(cuts)
    for it in range(11):
        for j in [2,3,4]:
            z=q[:,None,:].repeat(1,3,1)
            z[:,:,j]=(z[:,:,j]+tensor([-1,0,1])*.06/2**it).clamp(0,2 if j==4 else 1)
            vals=eval_vec(w,field(z.flatten(0,1))).reshape(-1,3)
            q=z[t.arange(len(q),device=device),vals.argmax(1)]
    return field(q)

pool=fixed[:0]
eta=.00113
mult=10.
record=(float("inf"),w.clone())
for it in range(200):
    if True:
        mine=t.cat([interfaces(),active(net,6)])
        dense=mine_full(w)
        pool=t.cat([pool,field(mine)])
        pool=pool[unique(pool,eval_vec(w,pool),1800,1e-5)]
        T=shell()
    L=t.cat([fixed,pool,dense,field(batch(12288)),field(batch(49152)[:12288])])
    R=eval_vec(w,L);V=eval_vec(w,T,True)
    if R.max().item()<-.001065 and (it==0 or V.max().item()<record[0]):
        record=(V.max().item(),w.clone())

    ir=unique(L,R,540,.00015); iv=unique(T,V,96,.001)
    M=L[ir];N=T[iv]
    J=jacfwd(lambda p:eval_vec(p,M))(w)*scale
    K=jacfwd(lambda p:eval_vec(p,N,True))(w)*scale
    mm=V.max().item()
    mat=np.vstack([np.column_stack([J.cpu().numpy(),np.zeros(len(M))]),np.column_stack([K.cpu().numpy(),-np.ones(len(N))])])
    rhs=t.cat([(-eta-R[ir]).clamp(min=-.0002),mm-V[iv]]).cpu().numpy()
    sol=linprog(np.r_[np.zeros(113),1.],A_ub=mat,b_ub=rhs,bounds=[(-radius,radius)]*113+[(None,None)],method='highs',options={'primal_feasibility_tolerance':1e-9})
    if not sol.success:break
    ds=tensor(sol.x[:-1])*scale
    # Newton-like feasibility correction. Enforce all newly active cuts,
    # keeping the terminal loss close to the predicted decrease.
    for refine in range(3):
        q=w+ds
        rq=eval_vec(q,L);vq=eval_vec(q,T,True)
        if rq.max().item()<=-eta+1e-9 and vq.max().item()<mm:break
        ix=unique(L,rq,480,.0001);iy=unique(T,vq,96,.00025)
        jac=jacfwd(lambda p:eval_vec(p,L[ix]))(q)*scale
        jacv=jacfwd(lambda p:eval_vec(p,T[iy],True))(q)*scale
        mat2=np.vstack([np.column_stack([jac.cpu().numpy(),np.zeros(len(ix))]),
                        np.column_stack([jacv.cpu().numpy(),np.zeros(len(iy))]),
                        np.column_stack([np.r_[np.eye(113),-np.eye(113)],-np.ones(226)])])
        rhs2=np.r_[t.cat([-eta-1e-9-rq[ix],mm+min(0.,.85*sol.x[-1])-vq[iy]]).cpu().numpy(),np.zeros(226)]
        proj=linprog(np.r_[np.zeros(113),1.],A_ub=mat2,b_ub=rhs2,
                     bounds=[(None,None)]*113+[(0,radius*.7)],method='highs',
                     options={'primal_feasibility_tolerance':1e-10})
        if not proj.success:break
        ds+=tensor(proj.x[:-1])*scale
    def loss(r,v):
        penal=(r+eta).relu()*1000
        return float(v.max()+mult*penal.max().square()+100*penal.square().mean())
    base_loss=loss(R,V); best=None
    for j in range(11):
        cand=w+ds*(.5**j)
        nr=eval_vec(cand,L)
        if nr.max().item()>max(R.max().item(),-.001045)+1e-10:continue
        nv=eval_vec(cand,T,True)
        score=loss(nr,nv)
        if score<base_loss and (best is None or score<best[0]):best=(score,cand,j)
    if best:
        w=best[1]
        vector_to_parameters(w.clone(),net.parameters())
        radius=min(.005,radius*(1.15 if best[2]<=1 else .78))
    else: radius*=.5
    mult=min(1e4,mult+float((R+eta).relu().max())*1000)
    if it%2==0:print(it,mm,R.max().item(),radius,flush=True)
    if radius<1e-7 or mm<target:break
vector_to_parameters(record[1],net.parameters())
audit(idx)
