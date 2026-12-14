import cupy as cp, numpy as np
print(cp.cuda.runtime.getDeviceProperties(0)['name'])
kernel=cp.RawKernel(r'''
extern "C" __global__ void plunge(double *out,double *seed,int N,int steps,double b,double c,double V){
 int i=blockDim.x*blockIdx.x+threadIdx.x;
 if(i>=N*N)return;
 double w=seed[3*i],T=seed[3*i+1];
 double h=T/steps,y[6]={seed[3*i+2],0,w,-1,0,0},k[6]={},z[6],sum[6];
 int turns=0;
 for(int j=0;j<steps;j++){
 double prev=y[1];
 for(int l=0;l<4;l++){
 double f=l==0?0:(l==3?1:.5);
 for(int m=0;m<6;m++)z[m]=y[m]+f*h*k[m];
 double x=z[0],u=z[1],v=z[2],p=z[3],q=z[4],s=z[5],a=b/(1.0000001+b*(T-(j+f)*h)/c),g=sqrt(q*q+s*s);
 k[0]=u;k[1]=v*v/x-1/(x*x)-a*(g?q/g:1);k[2]=-u*v/x-a*(g?s/g:0);
 k[3]=q*(v*v-2/x)/(x*x)-s*u*v/(x*x);k[4]=-p+s*v/x;k[5]=(s*u-2*q*v)/x;
 for(int m=0;m<6;m++)sum[m]=(l?sum[m]:0)+(l==1||l==2?2:1)*k[m];
 }
 for(int m=0;m<6;m++)y[m]+=h*sum[m]/6;
 if(prev<0&&y[1]>=0)turns++;
 if(y[0]<.0069 || (y[0]>1 && j<steps-1))return;
 }
 if(y[1]>0 && y[0]>.98 && y[0]<1.02){
 out[4*i]=y[0]-1;out[4*i+1]=(y[4]*y[2]-y[5]*y[1])/hypot(y[4],y[5]);out[4*i+2]=turns;
 out[4*i+3]=V*sqrt(fmax(0.,y[1]*y[1]+y[2]*y[2]-2/y[0]));}
}''','plunge')
R=6578.137*140.56362666731277
V=(398600.44/R)**.5

import sys
a=np.loadtxt(sys.argv[1]+'.dense')
f=a[(a[:,5]>.94)&(a[:,6]<0)&(a[:,7]<.5)]
# Limit each cell to its maximizer, then use its mass as a proxy for remaining flight time.
_,idx=np.unique(f[:,:2],axis=0,return_index=True)
f=f[np.sort(idx)]
print('active (x,z,s,R)',f[:,[5,6,7,13]],flush=True)
rng=np.random.default_rng(319)
b=.001888*R**2/2028/398600.44
c=41.0898635/V
for mode,N,steps in [(0,512,4096),(1,256,4096)]:
 k=N*N
 p=f[rng.integers(len(f),size=k)]
 tau=.05*p[:,7]/(1-p[:,7])*c/b
 w=np.sqrt(np.clip((p[:,8]+2/p[:,5])*(1-p[:,6]**2),0,1.5))
 seed=np.empty((k,3));seed[:,2]=.99999999
 if mode==0:
    seed[:,0]=np.clip(w+rng.normal(0,.27,k),.12,1.32)
    seed[:,1]=np.clip(tau+rng.uniform(.2,4.7,k),.5,6.)
 else:
    seed[:,0]=.5389+rng.uniform(-.00035,.00035,k)
    seed[:,1]=1.16508+rng.uniform(-.00035,.00035,k)
 out=cp.full((k,4),cp.nan)
 sd=cp.asarray(seed)
 kernel((k//128,),(128,),(out,sd,np.int32(N),np.int32(steps),np.float64(b*(1-3e-7)),np.float64(c),np.float64(1000*V)))
 v=out.get()
 for count in np.unique(v[np.isfinite(v[:,0]),2]):
    ids=np.flatnonzero((v[:,2]==count)&np.isfinite(v).all(axis=1))
    if not len(ids):continue
    ix=ids[np.argmin(np.linalg.norm(v[ids,:2],axis=1))]
    print('mode, turns, sample count, seed, residuals, speed estimate',mode,count,len(ids),seed[ix],v[ix],flush=True)
    if mode and count==1:np.savetxt('shoot_seed.txt',seed[ix],fmt='%.17g')
