import torch as t, json, math, sys, os, numpy as np
from pathlib import Path
t.set_default_dtype(t.float64)
t.manual_seed(319)
device='cuda' if t.cuda.is_available() else 'cpu'
def tensor(v):return t.as_tensor(v,dtype=t.float64,device=device)
def rand(n):return t.rand(n,device=device)
g=json.load(open('best.json'))
X,Z,U,H=[tensor(g[k]) for k in ('x','z','U','H')]
B=.001888*(140.56362666731277*6578.137)**2/(2028*398600.44)
C=41.0898635/math.sqrt(398600.44/(140.56362666731277*6578.137))
class Net(t.nn.Module):
 def __init__(self):
    super().__init__()
    self.f=t.nn.Sequential(t.nn.Linear(3,8),t.nn.Tanh(),t.nn.Linear(8,8),t.nn.Tanh(),t.nn.Linear(8,1))
    with t.no_grad():
        self.f[0].weight.mul_(2)
        self.f[2].weight.mul_(2)
        self.f[4].weight.zero_();self.f[4].bias.zero_()
    self.to(device)
 def save(self,name):
    a=t.cat([p.detach().flatten() for p in self.parameters()]).cpu().numpy()
    np.savetxt(name+'.net',a[None],fmt='%.17g')
 def restore(self,name):
    a=tensor(np.loadtxt(name+'.net'));i=0
    with t.no_grad():
        for p in self.parameters():
            p.copy_(a[i:i+p.numel()].reshape(p.shape));i+=p.numel()
 def forward(self,x,z,s):
    return self.f(t.stack([x,z,s],1)).flatten()
def batch(n):
    assert n%24==0
    k=n//24
    i=t.randint(18,(n,),device=device);j=t.randint(20,(n,),device=device)
    a=rand(n);v=rand(n);d=rand(n)
    # First 6/24 exact faces. Next 6/24 final dive and perigee.
    i[:k]=0;a[:k]=0;i[k:2*k]=17;a[k:2*k]=1
    j[2*k:3*k]=0;v[2*k:3*k]=0;j[3*k:4*k]=19;v[3*k:4*k]=1
    d[4*k:5*k]=0;d[5*k:6*k]=2
    i[6*k:9*k]=5;j[6*k:9*k]=t.randint(8,12,(k*3,),device=device)
    i[9*k:12*k]=t.randint(4,18,(k*3,),device=device)
    d[6*k:12*k]*=.5
    d[12*k:14*k]=1;d[14*k:16*k]=2
    d[16*k:18*k]+=1;d[18*k:20*k]=0
    a[20*k:22*k].round_();v[22*k:].round_()
    # d=[0,1] linear grid coordinate or [1,2] tail s=(2+d-1)/3.
    return t.stack([i,j,a,v,d],1)
def field(P):
    i,j=P[:,:2].long().T
    a,v,d=P[:,2:].T
    x=X[i]+(X[i+1]-X[i])*a;z=Z[j]+(Z[j+1]-Z[j])*v
    s=t.where(d<=1,2*d/(1+2*d),(1+d)/3)
    def basis(x):return t.stack([(1-x)*(1-2*x),4*x*(1-x),x*(2*x-1)],1),t.stack([4*x-3,4-8*x,4*x-1],1)
    A,D=basis(a);E,F=basis(v)
    off=t.arange(3,device=device)
    idx=((2*i[:,None]+off)[:,:,None],(2*j[:,None]+off)[:,None,:])
    L=U[idx];diff=H[idx]-L;G=L+d.clamp(max=1)[:,None,None]*diff
    def prod(l,m,r):return (m*l[:,:,None]*r[:,None,:]).sum((1,2))
    return t.stack([x,z,s,prod(A,G,E),prod(D,G,E)/(X[i+1]-X[i]),prod(A,G,F)/(Z[j+1]-Z[j]),prod(A,diff,E)*10,d],1)
def residual(net,L):
    x,z,s,W,wx,wz,wn,d=L.T
    xyz=L[:,:3].detach().requires_grad_()
    y=net.f(xyz).flatten()
    p,q,r=t.autograd.grad(y.sum(),xyz,create_graph=True)[0].T
    Y=W+y+2/x
    Zp=wz+q;sn=1-z*z
    D=-z*(wx+p)-Zp*sn*(1/x-1/(x*x*Y))
    force=B*((1-s)/ (1-.95*s)*t.sqrt(4+sn*(Zp/Y)**2)+(t.where(d<1,wn,t.where(d==1,wn.clamp(min=0),0.))+20*(1-s)**2*r)/(C*t.sqrt(Y)))
    return t.maximum(D,D+force)
if __name__=='__main__':Net().save('zero')
