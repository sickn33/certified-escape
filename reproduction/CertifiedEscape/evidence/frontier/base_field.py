"""Research diagnostic. Quantify what additional local degrees of freedom can do."""
import os
for t in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','RAYON_NUM_THREADS'): os.environ[t]='1'
import json,numpy as np
from pathlib import Path
from scipy import sparse as sp
from itertools import product
g=json.loads(Path('best.json').read_text())
X0,Z0,U0,H0=[np.asarray(g[k]) for k in ('x','z','U','H')]
mu=398600.44; R=6578.137*140.56362666731277
b=.001888*R**2/(2028*mu); c=41.0898635/np.sqrt(mu/R)
def speed(e):return np.sqrt(e*mu/R)*1000
def basis(x):
 return np.stack([(1-x)*(1-2*x),4*x*(1-x),x*(2*x-1)],1),np.stack([4*x-3,4-8*x,4*x-1],1)
def expand(x,ref):
    return np.sort(np.r_[x,[(x[i]+x[i+1])/2 for i in ref]])
def interp(x0,x):
    i=np.clip(np.searchsorted(x0,x)-1,0,len(x0)-2)
    a=basis((x-x0[i])/(x0[i+1]-x0[i]))[0]
    A=np.zeros((len(x),len(x0)*2-1));A[np.arange(len(i))[:,None],2*i[:,None]+np.arange(3)]=a
    return A
class Model:
 def __init__(self,tag='b05',mesh=0,D=(0,1),start=None):
    self.tag=tag;self.w=np.loadtxt(tag+'.net') if tag else np.zeros(217)
    self.X=X0.copy();self.Z=Z0.copy()
    if mesh>=1:
        self.X=expand(self.X,[4,5,6,7,8,11,15,16,17])
        self.Z=expand(self.Z,[1,2,3,4,5,6,7,8,14,16,17,18,19])
    if mesh>=2:
        self.X=expand(self.X,[4,5,6,7,8,9,10,11,12,13,14,18,20,22,23,24,25,26])
        self.Z=expand(self.Z,[1,2,3,4,5,6,7,8,9,10,11,12,13,24,25,26,27,28,29,30,31,32])
    if mesh>=3:
        self.X=expand(self.X,range(4,len(self.X)-1))
        self.Z=expand(self.Z,range(len(self.Z)-1))
    self.D=np.array(D,float)
    assert self.D[0]==0 and self.D[-1]==1 and np.all(np.diff(self.D)>0)
    self.n=len(self.X)-1;self.m=len(self.Z)-1;self.l=len(D)
    self.xx=expand(self.X,range(self.n));self.zz=expand(self.Z,range(self.m))
    self.shape=(self.l,len(self.xx),len(self.zz))
    self.dim=np.prod(self.shape)
    self.K=len(self.xx)*len(self.zz)
    self.ix=np.arange(self.dim).reshape(self.shape)
    self.Xd=np.diff(self.X);self.Zd=np.diff(self.Z);self.Dd=np.r_[np.diff(self.D),1.]
    self.offset=np.array([i*len(self.zz)+j for i,j in product(range(3),repeat=2)])
    self.base=self.lift(X0,Z0,[0,1],np.array([U0,H0])).ravel()
    self.theta=self.base.copy()
    if start:
        v=np.load(start)
        self.theta=self.lift(v['x'],v['z'],v['d'],v['state']).ravel()
 def lift(self,x,z,d,state):
    A=interp(x,self.xx);B=interp(z,self.zz)
    G=A@state@B.T
    i=np.clip(np.searchsorted(d,self.D)-1,0,len(d)-2)
    a=((self.D-np.array(d)[i])/(np.array(d)[i+1]-np.array(d)[i]))[:,None,None]
    return G[i]+a*(G[i+1]-G[i])
 def saved(self,name):
    np.savez(name,x=self.X,z=self.Z,d=self.D,state=self.theta.reshape(self.shape),net=self.w,baseline=self.base.reshape(self.shape))
 def neural(self,x,z,s):
    p=self.w
    A=p[:36].reshape(12,3);B=p[48:192].reshape(12,12)
    h=np.tanh(np.stack([x,z,s],1)@A.T+p[36:48])
    g=np.tanh(h@B.T+p[192:204])
    qx,qz,qs=(((((1-g*g)*p[204:216])@B)*(1-h*h))@A).T
    return g@p[204:216]+p[216],qx,qz,qs*20*(1-s)**2
 def point(self,p,net=None):
    i,j,k=p[:,:3].astype(int).T
    a,t,f=p[:,3:].T
    dx=self.Xd[i];dz=self.Zd[j];dd=self.Dd[k]
    x=self.X[i]+dx*a;z=self.Z[j]+dz*t
    tail=k==self.l-1
    d=self.D[k]+dd*f
    s=np.where(tail,(2+f)/3,2*d/(1+2*d))
    inv=(1-s)/(1-.95*s)
    A,Da=basis(a);E,De=basis(t)
    def prod(l,r):return (l[:,:,None]*r[:,None,:]).reshape(-1,9)
    L=prod(A,E);P=prod(Da,E)/dx[:,None];Q=prod(A,De)/dz[:,None]
    I=(k*self.K+2*i*len(self.zz)+2*j)[:,None]+self.offset
    J=I+self.K*(~tail[:,None])
    V=self.theta[I];H=self.theta[J];G=V+(H-V)*f[:,None]
    if net is None:net=self.neural(x,z,s)
    y,nx,nz,nn=net
    W=y+(L*G).sum(1); wx=nx+(P*G).sum(1);wz=nz+(Q*G).sum(1)
    wn=nn+(L*(H-V)).sum(1)*10/dd
    Y=W+2/x
    return x,z,W,wx,wz,wn,Y,inv,L,P,Q,I,J,f,dd,tail
 def calc(self,p,jac=False,terminal=False):
    x,z,W,wx,wz,wn,Y,inv,L,P,Q,I,J,f,dd,tail=self.point(p)
    def sparse(l,ds=0):
        mat=sp.csr_matrix((np.hstack(((1-f[:,None])*l-ds,f[:,None]*l+ds)).ravel(),np.hstack((I,J)).ravel(),np.arange(0,18*len(x)+1,18)),shape=(len(x),self.dim))
        mat.eliminate_zeros()
        return mat
    if terminal:return (W,sparse(L)) if jac else W
    sn=1-z*z;Yc=Y.clip(min=.0001)
    alpha=1/x-1/(x*x*Yc)
    D=-z*wx-sn*wz*alpha
    root=np.sqrt(4+sn*(wz/Yc)**2)
    b1=b*inv; b2=b/(c*np.sqrt(Yc))
    R=D+b1*root+b2*wn
    if not jac:return np.stack((D,R,-Y),1)
    dy=-sn*wz/(x*x*Yc**2);dq=-sn*alpha
    D0=dy[:,None]*L-z[:,None]*P+dq[:,None]*Q
    cy=-b1*sn*wz*wz/(Yc**3*root)-.5*b2*wn/Yc
    cq=b1*sn*wz/(root*Yc**2)
    D1=D0+cy[:,None]*L+cq[:,None]*Q
    return [(D,sparse(D0)),(R,sparse(D1,(10*b2*(~tail)/dd)[:,None]*L)),(-Y,sparse(-L))]
 def cells(self,min_i=4):
    return np.array(list(product(range(min_i,self.n),range(self.m),range(self.l))),float)
 def samples(self,pts,min_i=4):
    q=self.cells(min_i)
    return np.hstack((np.repeat(q,len(pts),axis=0),np.tile(pts,(len(q),1))))
 def terminal(self,N=21,M=9):
    return np.array([[self.n-1,j,k,(x-self.X[-2])/self.Xd[-1],t,f] for j,k,x,t,f in product(range(self.m),range(self.l),[.999999,1.000001],np.linspace(0,1,N),np.linspace(0,1,M))])
