"""Shoot the adjoint equations on a CUDA device. All outputs are proposals."""
from adjoint import *
import cupy as cp
from sections import settings
print(cp.cuda.runtime.getDeviceProperties(0)['name'],flush=True)
solveall=cp.RawKernel(r'''
__device__ void integ(double h,double j,double* z,double b,double c,double* samples,int N){
 double d=1./N;
 for(int k=0;k<6;k++)z[k]=(k==0||k==4?1:(k==2?j:0));
 double r[6]={};
 for(int i=0;i<=N;i++){
  if(samples && i%(N/128)==0)for(int k=0;k<6;k++)samples[(i*128/N)*6+k]=z[k];
  if(i==N)return;
  double sum[6]={};
  for(int m=0;m<4;m++){
   double a=(m==0?0.:(m==3?1.:.5));
   double w=(i+a)*d;
   double y[6];
   for(int k=0;k<6;k++)y[k]=z[k]+a*d*r[k];
   double x=y[0],p=y[1],j=y[2],f=y[3],g=y[4],G=y[5];
   double U=b/(1.002+b*h*(1-w)/c),K=j/(x*x*x);
   double V=sqrt(f*f+h*h*G*G*x*x),at=V?U*h*G*x/V:0,ar=V?-U*f/V:-U;
   r[0]=h*p;r[1]=h*((j*j/x-1)/x/x+ar);r[2]=h*x*at;r[3]=g;
   r[4]=-h*h*(f*(3*K*K*x*x-2/(x*x*x))+at*h*G);r[5]=2*f*K;
   for(int k=0;k<6;k++)sum[k]+=(m==0||m==3?1:2)*r[k];
  }
  for(int k=0;k<6;k++)z[k]+=d*sum[k]/6;
 }
}
extern "C" __global__ void refs(double* seeds,double* out,int n,double b,double c){
 int i=blockDim.x*blockIdx.x+threadIdx.x;
 if(i>=n)return;
 double x=seeds[3*i], h=seeds[3*i+1],j=seeds[3*i+2];
 double z[6],u[6],v[6];
 for(int it=0;it<10;it++){
   int N=(it<6?128:768);
   integ(h,j,z,b,c,0,N);integ(h+1.e-6,j,u,b,c,0,N);integ(h,j+1.e-6,v,b,c,0,N);
   double a=u[0]-z[0],p=u[1]-z[1],e=v[0]-z[0],q=v[1]-z[1],det=a*q-e*p;
   h-=(q*(z[0]-x)-e*z[1])*1.e-6/det;
   j-=(a*z[1]-p*(z[0]-x))*1.e-6/det;
 }
 double* P=out+i*(129*6+2);P[0]=h;P[1]=j;
 integ(h,j,z,b,c,P+2,768);
}''','refs')
if __name__=='__main__':
    rows=[];names=[]
    for t in (5,8,10,12):
        h=settings(t)
        f=json.load(open(f'path/results/arc{t:02d}.json'))['segments'][0]
        for j in range(128,224):
            x=np.sqrt(1-2*float(h['L'])*(j+.5)/256)
            rows.append([x,float(f['duration']),float(f['knots'][0][3])])
            names.append((t,j))
    n=len(rows)
    device=cp.asarray(rows,dtype=cp.float64)
    results=cp.empty((n,129*6+2),dtype=cp.float64)
    solveall(((n+31)//32,),(32,),(device,results,np.int32(n),np.float64(b),np.float64(c)))
    curves=results.get()
    answer=[]
    for k,out in enumerate(curves):
        t,j=names[k];y=out[2:].reshape(-1,6)
        assert np.isfinite(y).all() and abs(rows[k][0]-y[-1,0])+abs(y[-1,1])<2.e-10
        answer.append(pack(t,j,out[0],np.linspace(0,1,len(y)),y))
    print('SHOTS',n,'durations',float(min(curves[:,0])),float(max(curves[:,0])),flush=True)
    Path('proposed.json').write_text(json.dumps(answer,separators=(',',':'))+'\n')
