"""Artificial-curve proposals only. No simulated trajectory can authorize a claim."""
import numpy as np,cupy as cp,json
print('DEVICE',cp.cuda.runtime.getDeviceProperties(0)['name'],flush=True)
solve=cp.RawKernel(r'''
__device__ double run(const double* d,double b,double rate,double r,double alpha,double beta,double &e){
 double h=d[0]/40;
 double X=sqrt(1-2*d[1]*r);
 double y[3]={X,0.,sqrt(d[2]+d[3]*r+2/X-4.e-8)},k[3]={0.,0.,0.};
 for(int j=0;j<40;j++){
   double sum[3]={};
   for(int a=0;a<4;a++){
    double step=(a==0?0.:(a==3?1.:.5)),q=(j+step)/40;
    double x=y[0]+h*step*k[0],p=y[1]+h*step*k[1],w=y[2]+h*step*k[2];
    double th=d[12];
    for(int t=11;t>=5;t--)th=th*q+d[t];
    th+=alpha*(1-q)+beta;
    double T=b*(1.-2.e-6)/(1+b*d[0]*(1-q)/62.582621);
    k[0]=p;k[1]=(w*w-1/x)/x+T*sin(th);k[2]=-w*p/x+T*cos(th)+rate;
    for(int t=0;t<3;t++)sum[t]+=(a==1||a==2?2.:1.)*k[t];
   }
   for(int t=0;t<3;t++)y[t]+=h*sum[t]/6;
 }
 e=y[1]*y[1]+y[2]*y[2]-2;
 return y[0]-1;
}
extern "C" __global__ void shoot(const double *data, double *out,int n,int N,int M,double b,double scale){
 int i=blockDim.x*blockIdx.x+threadIdx.x;
 if(i>=n)return;
 int c=i/(256*N*M),j=i/(N*M)%256,l=(i/M)%N,m=i%M;
 const double* d=data+13*(256*(c%4)+j);
 double r=(j+(.0001+.9998*l/(N-1)))/256;
 double beta=.04*(2.*m/(M-1)-1),rate=c>=4?.00049999:0;
 if(fabs(r-d[4])>.17)return;
 double a=-.7,t=.7,e,v=run(d,b,rate,r,a,beta,e);
 if(v>0||run(d,b,rate,r,t,beta,e)<0)return;
 for(int k=0;k<28;k++){
    double mid=(a+t)*.5;
    if(run(d,b,rate,r,mid,beta,e)>0)t=mid;else a=mid;
 }
 double A=(a+t)*.5;
 double res=run(d,b,rate,r,A,beta,e);
 if(e<=0||fabs(res)>1.e-9)return;
 out[6*i]=scale*sqrt(e);out[6*i+1]=r;out[6*i+2]=A;
 out[6*i+3]=beta;out[6*i+4]=j;out[6*i+5]=rate;
}
''','shoot')
V=6578.137*140.56362666731277
b=.001888*V*V/(2028*398600.44)
scale=1000*np.sqrt(398600.44/V)
p=cp.asarray(np.loadtxt('seeds.txt'));assert p.shape==(1024,13)
N=13;M=29
n=N*M*256*8
o=cp.full((n,6),-1.,dtype=cp.float64)
solve(((n+127)//128,),(128,),(p,o,np.int32(n),np.int32(N),np.int32(M),np.float64(b),np.float64(scale)))
a=o.get().reshape(8,-1,6)
result={}
for c in range(8):
    h=(5,8,10,12)[c%4]
    key='%02d-%d'%(h,c//4)
    v=a[c]
    ix=np.argsort(-v[:,0])
    result[key]=v[ix[:128]].tolist()
    print('SEARCH',key,'trials',len(v),'matched',int((v[:,0]>0).sum()),'estimate',v[ix[0]].tolist(),flush=True)
with open('proposals.json','w') as f:json.dump(result,f)
