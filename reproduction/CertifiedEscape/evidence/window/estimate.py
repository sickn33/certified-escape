"""Measure how much of a strict timed comparison survives a shorter horizon. Not a proof."""
import os
for t in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):os.environ[t]='1'
import numpy as np,sys,json
from pathlib import Path
C0=398600.44/(6578.137*140.56362666731277)*1e6
class Flight:
    def __init__(self,id):
        self.w=np.loadtxt('p'+id+'.net')
        self.inlet=np.loadtxt('p'+id+'.in',skiprows=3)
        f=Path('p'+id+'.in').read_text().splitlines()
        self.params=np.fromstring(f[1],sep=' ').reshape(8,2).mean(1)
        self.b,self.c=np.fromstring(f[0],sep=' ').reshape(2,2).mean(1)
        self.T=self.params[0]
    def field(self,r,y,u,q):
        w=self.w;T,L,M,S,E,K,D,H=self.params
        a=np.stack(np.broadcast_arrays(r,y,u,q),-1)-.5
        A=w[:32].reshape(8,4)
        l=np.tanh(a@A.T+w[32:40]);v=np.tanh(l*w[40:48]+w[48:56])
        W=E+4*T*q*(K+T*q)+(1+q)/250+w[68]+v@w[56:64]+a@w[64:68]
        z=(((1-l*l)*(1-v*v)*w[56:64]*w[40:48])@A)+w[64:68]
        z[...,3]+=4*T*K+8*T*T*q+.004
        return W,z
    def domain(self,q):
        T,L,M,S,E,K,D,H=self.params
        return (1-q)**2*(1+D*q),q,(1-q)*(1+H*q)
    def gap(self,q):
        m,_,w=self.domain(q)
        _,a,b,c,x,y=self.inlet.T
        ok=a<=m
        r=(a[:,None]+(np.minimum(m,b)-a)[:,None]*np.linspace(0,1,7))[ok]
        u=np.linspace(0,w,9)
        W,G=self.field(r[:,:,None],0,u,q)
        d=W-(c[ok,None,None]+x[ok,None,None]*r[:,:,None]+y[ok,None,None]*u)
        i,j,k=np.unravel_index(d.argmin(),d.shape)
        return d.min(),(r[i,j],u[k],G[i,j,k,3])
    def terms(self,q,a=0,n=12):
        T,L,M,S,E,K,D,H=self.params
        rm,ym,um=self.domain(q)
        r,y,u=np.meshgrid(np.linspace(0,rm,n+1),np.linspace(0,ym-a,n+1),np.linspace(0,um,6),indexing='ij')
        r,y,u=[v.ravel() for v in (r,y,u)]
        W,G=self.field(r,y,u,q)
        s=S*u;p=M*y
        x2=1-2*L*r-2*T*(1-q)*p;x=np.sqrt(x2)
        Y=W+2/x
        h=T*G[:,1]/M-T*T/L*(1-q)*G[:,0]
        cst=-G[:,3]-h*(W+1/x)
        base=4*T*T*Y-4*T*p*h+x2*h*h
        inv=(1-s)/(1-.95*s)
        rad=(1-s)**2*(20*T/self.c/S)*G[:,2]
        nom=cst+self.b*(np.sqrt(base)*inv+rad)
        return h,cst,base,rad,inv,nom
    def turn(self,dt,N=160):
        # Integrate the limiting scalar drift as a diagnostic only.
        T=self.T
        a=1-dt/T
        if abs(a)<1.e-12:a=0.
        f,state=self.gap(a)
        D=np.full(3,f);h=(1-a)/N
        for q in a+(np.arange(N)+.5)*h:
            c,co,base,r,i,nom=self.terms(q)
            g=2*T*T*self.b*i/np.sqrt(base)-c
            D[0]+=h*(.001*T*1.78+D[0]*g.min())
            D[1]+=h*min((-nom+D[1]*g).min(),(-co-c*D[1]).min())
            D[2]+=h*(-co-c*D[2]-self.b*(r+i*np.sqrt(base-4*T*T*D[2]))).min()
        W,_=self.field(0,np.linspace(0,1,201),0,1.)
        return np.sqrt((W.max()-D)*C0),f,np.round(state,5)
if __name__=='__main__':
    for id,values in (('05',[.05,.045,.04]),('08',[.08,.07,.06,.05]),('10',[.1,.09,.08]),('12',[.12,.11,.10,.08,.05])):
        a=Flight(id)
        for t in values:
            y,f,s=a.turn(t)
            print(id,t,y.round(5),round(f,5),s,flush=True)
