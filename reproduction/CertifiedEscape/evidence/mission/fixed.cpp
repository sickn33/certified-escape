#define main body_main
#include "check.cpp"
#undef main
#include <queue>
#include "gain.h"
struct T{int j,mode;double a,b,d,e,h;bool operator<(const T& t)const{return h<t.h;}};
int main(int argc,char**argv){
 if(argc!=4)return 2;
 long ppm=stol(argv[3]);
 if(ppm<0||ppm>100000)return 2;
 I excess=I(double(ppm))/1000000;
 readnet(argv[1]);int k=atoi(argv[2]);if(k<0||k>1)return 2;I slope=k?second:first,off=k?intercept:I(0);
 int n,m;double span,bl,bh,cl,ch;cin>>n>>m>>span>>bl>>bh>>cl>>ch;
 if(n!=18||m!=20)return 2;
 vector<double>x(n+1),z(m+1),u((2*n+1)*(2*m+1)),h(u.size());for(auto p:{&x,&z,&u,&h})for(auto&v:*p)cin>>v;
 if(!cin||z[10]!=0)return 2;
 if(span!=0.1)return 3;
 I X=1,dx=I(x[18])-x[17],r=2*(X-x[17])/dx-1;
 if(r.l<-1||r.h>1)return 4;
 I S=excess/(excess+beta_mass);
 I d=excess/I(span);
 priority_queue<T> pq;
 long long boxes=0;
 Poly A[20],B[20];
 double lower=-1e30;
 auto add=[&](T t){
   int j=t.j;
   I dz=I(z[j+1])-z[j],v(t.a,t.b),p(t.d,t.e);
   I Z=I(z[j])+(1+v)*.5*dz;
   F f=field(A[j],r,v,dx,dz),g=field(B[j],r,v,dx,dz);
   N y=net(X,Z,S);
   I gx=f.ux+d*(g.ux-f.ux)+y.x-gain*(off+slope*Z);
   I gv=(f.uz+d*(g.uz-f.uz)+y.z-gain*X*slope)*dz*.5;

   auto choose=[](I arg,I deriv){
      return deriv.l>=0?arg.h:deriv.h<=0?arg.l:(arg.l+arg.h)*.5;
   };
   I xc=1;
   I vc=choose(v,gv);
   I rc=2*(xc-x[17])/dx-1,zc=I(z[j])+(1+vc)*.5*dz;
   I sc=S,dc=d;
   I fv=field(A[j],rc,vc,dx,dz).u;
   I val=fv+dc*(field(B[j],rc,vc,dx,dz).u-fv)+net(xc,zc,sc).v-gain*xc*(off+slope*zc);
   lower=max(lower,val.l);
   t.h=(val+(X-xc)*gx+(v-vc)*gv).h;
   pq.push(t);boxes++;
 };
 for(int j=10;j<m;j++){
    A[j]=make(u,17,j,41);B[j]=make(h,17,j,41);
    for(int k=0;k<16;k++){
      add({j,0,-1+k*.125,-1+(k+1)*.125,0,0,0});

    }
 }
 for(int it=0;it<400;it++){
   auto l=pq.top();pq.pop();auto h=l;
   if((l.b-l.a)*.1>(l.e-l.d)){l.b=h.a=(l.b+l.a)/2;}
   else l.e=h.d=(l.d+l.e)/2;
   add(l);add(h);
 }
 cout<<setprecision(17)<<boxes<<" "<<pq.top().h<<" "<<lower<<endl;
 return 0;
}
