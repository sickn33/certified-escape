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
# Trust-region model with a separate correction of the readout.
# Each step is accepted only after the nonlinear sampled constraints are
# re-evaluated. All promoted checkpoints need a separate MPFR proof.
rad=.006
def cut(w,P,incumbent,rad,top=170,readout=False):
    r=cost(w,P);e=deficit(w);vt=graph(w,T)[0]
    ir=unique(P,r,top,.011);ie=unique(E,e,65,.013);iv=vt.topk(18).indices
    n0=len(ir)+len(ie)
    mask=56 if readout else 0
    m=mult[mask:];nw=len(m)
    def f(a):
        if mask:a=t.cat([w[:mask],a])
        return t.cat([cost(a,P[ir]),levels[ie]+pad-graph(a,E[ie])[0],graph(a,T[iv])[0]-incumbent])
    x=w[mask:]
    J=(jacfwd(f)(x)*m).cpu().numpy()
    z=np.r_[np.ones(n0),np.zeros(len(iv))]
    A=np.column_stack([J,z-1,-z,np.zeros((len(z),nw))])
    ww=x.cpu().numpy()
    bounds=[(max(-rad,(-L-y0)/g),min(rad,(L-y0)/g)) if g else (0.,0.) for y0,L,g in zip(ww,lim[mask:],m.cpu().numpy())]
    bounds+=[(None,None),(0,None)]
    rhs=-f(x).cpu().numpy()
    ident=np.eye(nw)
    pnlty=(.0015 if readout else float(os.environ.get('L1','.00003')))
    A=np.vstack([A,np.column_stack([ident,np.zeros((nw,2)),-ident]),np.column_stack([-ident,np.zeros((nw,2)),-ident])])
    sol=linprog(np.r_[np.zeros(nw),1.,200.,np.full(nw,pnlty)],A_ub=A,b_ub=np.r_[rhs,np.zeros(2*nw)],bounds=bounds+[(0,None)]*nw,method='highs',options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-9})
    if not sol.success:
        print('LP',sol.message,flush=True)
        return t.zeros_like(w),0.
    step=t.zeros_like(w);step[mask:]=tensor(sol.x[:nw])*m
    return step,sol.x[nw]
def merit(r,e,F):
    return F+100*max(0.,r,e)
def valid(r,e):
    return r<eta-.00105 and e<.7*pad
def follow(w,P):
    r=cost(w,P)
    q=P[unique(P,r,100,.045)]
    for j in range(10):
        q=q.detach().requires_grad_()
        g=t.autograd.grad(cost(w,q).sum(),q)[0]
        q=(q.detach()+g.sign()*(.012*.48**j)).clamp(0,1)
    return q
total=0
incumbent=(float('inf'),w.clone())
for it in range(int(iterations)):
    R=sample(32768)
    rough=t.cat([fixed,pool,R])
    adv=mine(w,rough)
    P=t.cat([rough,adv])
    r,e,stat=values(w,P)
    if valid(r,e) and stat<incumbent[0]:incumbent=(stat,w.clone())
    if it%5==0:
        print('ITER',it,'score',round(stat,10),'constraints',r,e,'radius',rad,'maxima',stat,'record',incumbent[0],flush=True)
    ds,model=cut(w,P,stat,rad)
    old=merit(r,e,stat)
    best=(old,w,50,0.)
    for j in range(7):
        d=ds*.5**j
        trial=w+d
        rr,ee,ff=values(trial,P)
        if max(rr,ee)>5e-9 or ff>=stat:
            for k in range(3):
                dc,_=cut(trial,P,stat,rad*.28*.5**j,100,True)
                trial=trial+dc
                rr,ee,ff=values(trial,P)
                if max(rr,ee)<1e-8:break
        if merit(rr,ee,ff)<best[0]-1e-11:
            P=t.cat([P,follow(trial,P)])
            rr,ee,ff=values(trial,P)
            if merit(rr,ee,ff)<best[0]-1e-11 and valid(rr,ee):
                best=(merit(rr,ee,ff),trial,j,(stat-ff)/max(1e-11,-model*.5**j))
                if j==0 or best[3]>.3:break
    pool=P[unique(P,cost(best[1],P),2400,.004)]
    if best[2]<50:
        w=best[1]
        rad=min(.025,rad*(1.28 if best[2]==0 and best[3]>.25 else .77 if best[2]>1 or best[3]<.12 else 1.))
        total+=1
    else:rad*=.45
    if rad<1e-6:rad=.003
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
