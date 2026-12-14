"""Finite last-outbound clock. GPU fitting and adversarial search, no proof by samples."""
import sys,math,time,os,json,hashlib
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
import torch as t
from torch.func import jacfwd
from report import edges, const, settings, target as horizon_index
src,target,iterations,seed=sys.argv[1:5]
seed=int(seed)
t.set_default_dtype(t.float64)
t.manual_seed(seed)
t.set_num_threads(1)
dev='cuda'
print('device',t.cuda.get_device_name(),t.__version__,'seed',seed,'initial',src,hashlib.sha256(Path(src+'.net').read_bytes()).hexdigest(),flush=True)
def tensor(v):return t.as_tensor(v,dtype=t.float64,device=dev)
def rand(n,d=4):return t.rand((n,d),device=dev)
def axis(N):return t.linspace(0,1,N,device=dev)
def cart(*a):return t.cartesian_prod(*a)
bl,bh,cl,ch=map(float,const().split()[:4])
b,c=(bl+bh)/2,(cl+ch)/2
low=tensor([0.,0.,0.,0.]);span=tensor([1.,1.,1.,1.])
center=tensor([.5,.5,.5,.5])
params=settings(horizon_index())
T0,L0,M0,S0,E0,K,DX,HH=[float(params[k]) for k in ['T','L','M','S','E0','K','D','hh']]
base=tensor([0,0,0,1.])
print('domain',horizon_index(),T0,L0,M0,S0,E0,K,DX,HH,flush=True)
affine=target.startswith('af')
eta=float(os.environ.get('ETA','.030'))
pad=float(os.environ.get('PAD','.012'))
def graph(w,P):
    A=w[:32].reshape(8,4)
    h=t.tanh((P-center)@A.T+w[32:40])
    y=t.tanh(h*w[40:48]+w[48:56])
    q=P[:,3]
    value=E0+4*K*T0*q+4*T0*T0*q*q+.004*(1+q)+y@w[56:64]+(P-center)@w[64:68]+w[68]
    d=(((1-y*y)*w[56:64]*w[40:48]*(1-h*h))@A)+w[64:68]+base*(4*K*T0+8*T0*T0*q+.004)[:,None]
    return value,d
def metrics(w,P):
    A,Y,U,q=P.T
    r=A*(1-q)**2*(1+DX*q);y=Y*q;u=U*(1-q)*(1+HH*q)
    f,g=graph(w,t.stack([r,y,u,q],1))
    P0=M0*y;s=S0*u
    x2=1-2*L0*r-2*T0*(1-q)*P0
    x=x2.sqrt()
    v2=f+2/x
    dr,dy,du,dq=g.T
    H=(T0/M0)*dy-T0*T0/L0*(1-q)*dr
    rc=-dq-H*(f+1/x)
    rad=4*T0*T0*v2-4*T0*P0*H+x2*H*H
    rf=rc+b*((1-s)/(1-.95*s)*rad.clamp(min=1e-10).sqrt()+20*T0*(1-s).square()*du/(S0*c))
    scale=T0*v2.clamp(min=.1).sqrt()
    return t.stack([rc/scale+eta,rf/scale+eta,.02-dq,.25-f],1)
def cost(w,P):return metrics(w,P).amax(1)
def sample(n):
    assert n%32==0
    v=rand(n);l=n//32
    # 16/32 on exact cylinder faces. An additional 8/32 near the perigee.
    for j in range(8):v[j*2*l:(j+1)*2*l,j//2]=float(j%2)
    v[16*l:24*l,1]*=.08;v[16*l:24*l,3]*=.09
    v[24*l:26*l,2]=0
    return v
def unique(P,score,k,eps=.015):
    sel=score.topk(min(15*k,len(P))).indices
    X=P[sel].detach().cpu().numpy()
    _,order=np.unique(np.rint(X/eps),axis=0,return_index=True)
    return sel[np.sort(order)[:k]]
def mine(w,P):
    score=cost(w,P*span+low)
    q=P[unique(P,score,256,.05)]
    out=[q]
    for j in range(18):
        q=q.detach().requires_grad_()
        g=t.autograd.grad(cost(w,q*span+low).sum(),q)[0]
        q=(q.detach()+g.sign()*(.065*.61**j)).clamp(0,1)
        if j in [5,10,17]:out.append(q)
    return t.cat(out)
def inflow():
    row=tensor([[float(z) for z in line.split()] for line in edges().splitlines()[1:]])
    dl,dh,mask=row[:,1],row[:,2],row[:,0]
    a=cart(axis(5),axis(5))
    v=dl[:,None]+(dh-dl)[:,None]*a[:,0]
    xx=(1-mask[:,None])*v+mask[:,None]*.25;zz=mask[:,None]*v
    return t.stack([xx,zz,0*v+a[:,1],0*v],2).flatten(0,1),(row[:,3,None]+row[:,4,None]*xx+row[:,5,None]*a[:,1]).flatten()
E,levels=inflow()
def deficit(w):return levels+pad-graph(w,E)[0]
G=cart(axis(13),axis(17),axis(3),axis(12))
def terminal():
    ns=201
    y=axis(ns)
    return t.stack([0*y,y,0*y,0*y+1],1)
T=terminal();objective=tensor([1.])
def profile(w):
    return graph(w,T)[0].reshape(len(objective),-1).amax(1)
def objective_at(w):return float(profile(w)@objective)
def values(w,P):
    return float(cost(w,P).max()),float(deficit(w).max()),objective_at(w)
w=tensor(np.loadtxt(src+'.net'))
if src=='d00':
    assert float(t.linalg.norm(w[56:]))==0
if affine:assert float(t.linalg.norm(w[56:64]))==0
w0=w.clone()
# Optional exact C++ counterexamples and their neighborhoods.
fixed=G
if Path('replay.pts').exists():
    p=(tensor(np.loadtxt('replay.pts',ndmin=2))-low)/span
    fixed=t.cat([fixed,p.clamp(0,1),(p.repeat(80,1)+(rand(80*len(p))-.5)*.02).clamp(0,1)])
pool=G[:0]
mult=tensor([1.,.5,.26,.7]*8+[.9]*8+[.75]*8+[.6]*8+[.32]*8+[.8,.4,.15,.6,.7])
if affine:mult[:64]=0
lim=np.array([5,5,.9,4]*8+[3]*8+[3]*8+[2]*8+[2.8]*8+[8,8,2,6,6])
rad=.08
total=0
seen=None
incumbent=(float('inf'),w.clone())
for it in range(int(iterations)):
    R=sample(32768)
    rough=t.cat([fixed,pool,R])
    adv=mine(w,rough)
    Q=t.cat([rough,adv])
    P=Q*span+low
    r=cost(w,P);e=deficit(w);v=profile(w)
    stat=float(v@objective)
    if max(float(r.max()),float(e.max()))<-1e-8 and stat<incumbent[0]:incumbent=(stat,w.clone())
    if it%5==0:
        print('ITER',it,'score',round(stat,8),'constraints',float(r.max()),float(e.max()),'radius',rad,'maxima',*map(lambda a:round(a,6),v.tolist()),flush=True)
    ir=unique(Q,r,135,.024);ie=unique(E,e,65,.02)
    pool=Q[unique(Q,r,1250,.006)]
    vt=graph(w,T)[0].reshape(1,-1)
    ids=vt.topk(6,dim=1).indices+t.arange(1,device=dev)[:,None]*201
    qidx=ids.flatten()
    O=t.eye(1,device=dev)[t.arange(1,device=dev).repeat_interleave(6)]
    J=jacfwd(lambda a:t.cat([cost(a,P[ir]),levels[ie]+pad-graph(a,E[ie])[0],graph(a,T[qidx])[0]]))(w)*mult
    y=t.cat([r[ir],e[ie],vt.flatten()[qidx]-O@v])
    U=np.zeros((len(y),1));U[-len(qidx):]=-O.cpu().numpy()
    # Relaxed slacks in the LP guide recovery from newly mined cuts. Selection
    # is restricted to iterates passing all current nonlinear tests.
    z=np.r_[np.ones(len(ir)+len(ie)),np.zeros(len(qidx))][:,None]
    A=np.column_stack([J.cpu().numpy(),U,-z])
    rhs=-y.cpu().numpy()
    ww=w.cpu().numpy();m=mult.cpu().numpy()
    bounds=[(max(-rad,(-L-y0)/g),min(rad,(L-y0)/g)) if g else (0.,0.) for y0,L,g in zip(ww,lim,m)]
    bounds+= [(None,None)]*1+[(0,None)]
    # L1 tie breaker for sparse, stable steps on flat cuts.
    ident=np.eye(len(w))
    pnlty=float(os.environ.get('L1','.0015'))
    A=np.column_stack([A,np.zeros((len(A),len(w)))])
    A=np.vstack([A,np.column_stack([ident,np.zeros((len(w),2)),-ident]),np.column_stack([-ident,np.zeros((len(w),2)),-ident])])
    sol=linprog(np.r_[np.zeros(len(w)),objective.cpu().numpy(),400.,np.full(len(w),pnlty)],A_ub=A,b_ub=np.r_[rhs,np.zeros(2*len(w))],bounds=bounds+[(0,None)]*len(w),method='highs',options={'primal_feasibility_tolerance':1e-9})
    if not sol.success:raise RuntimeError(sol.message)
    ds=tensor(sol.x[:len(w)])*mult
    def merit(r,e,F):
        return F+200*max(0.,r,e)
    old=merit(float(r.max()),float(e.max()),stat)
    best=(old,w,50)
    for j in range(12):
        trial=w+ds*.5**j
        rr,ee,ff=values(trial,P)
        val=merit(rr,ee,ff)
        if val<best[0]-1e-10:best=(val,trial,j)
    if best[2]<50:
        w=best[1]
        rad=min(.12,rad*(1.22 if best[2]<2 else .8))
        total+=1
    else:rad*=.45
    if rad<1e-5:rad=.009
    final=max(float(r.max()),float(e.max()))
    if final>0:continue
    if stat<incumbent[0]+1e-9:seen=it
    if it>80 and seen is not None and it-seen>60:break
# Restoring a feasible incumbent. A strictly positive training buffer is
# omitted here, since the LP pushes many cuts exactly to the training margin.
R=sample(65536)
check=t.cat([fixed,pool,R]);check=t.cat([check,mine(w,check)])
ok=max(values(w,check*span+low)[:2])
if ok<min(eta*.45,pad*.6) and objective_at(w)<incumbent[0]:incumbent=objective_at(w),w.clone()
assert math.isfinite(incumbent[0])
w=incumbent[1]
print('EXPORT',target,iterations,total,incumbent[0],values(w,check*span+low),profile(w).tolist(),flush=True)
np.savetxt(target+'.net',w.cpu().numpy()[None],fmt='%.17g')
