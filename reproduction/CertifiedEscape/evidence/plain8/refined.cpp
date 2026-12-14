#define main body_main
#include "check.cpp"
#undef main
#include <queue>
struct T{int j,mode;double a,b,d,e,h;bool operator<(const T& t)const{return h<t.h;}};
int main(int argc,char**argv){
 if(argc!=2)return 2;
 readnet(argv[1]);
 int n,m;double span,bl,bh,cl,ch;cin>>n>>m>>span>>bl>>bh>>cl>>ch;
 if(n!=18||m!=20)return 2;
 vector<double>x(n+1),z(m+1),u((2*n+1)*(2*m+1)),h(u.size());for(auto p:{&x,&z,&u,&h})for(auto&v:*p)cin>>v;
 if(!cin||z[10]!=0)return 2;
 double margin=1e10;
 for(int i=0;i<n;i++){
   Poly p=make(h,i,10,41);
   for(int a=0;a<8;a++){
    I r(-1+a*.25,-1+(a+1)*.25);
    I X=I(x[i])+(r+1)*.5*(I(x[i+1])-x[i]);
    I val=field(p,r,-1,1,1).u+net(X,0,I(.85,1)).v+1/X;
    margin=min(margin,val.l);
   }
 }
 if(!(margin>0))return 3;
 I X=1+I(-1,1)/1000000,dx=I(x[18])-x[17],r=2*(X-x[17])/dx-1;
 if(r.l<-1||r.h>1)return 4;
 priority_queue<T> pq;
 long long boxes=0;
 Poly A[20],B[20];
 auto add=[&](T t){
   int j=t.j;I dz=I(z[j+1])-z[j];I Z=I(z[j])+(1+I(t.a,t.b))*.5*dz;
   I d=t.mode?I(1):I(t.d,t.e);
   I f[3];
   for(int k=0;k<3;k++){
      I v=I(t.a)+(I(t.b)-t.a)*(.5*k);
      I l=field(A[j],r,v,dx,dz).u,hv=field(B[j],r,v,dx,dz).u;
      I low=l+I(d.l)*(hv-l),high=l+I(d.h)*(hv-l); f[k]=I(min(low.l,high.l),max(low.h,high.h));
   }
   I mid=2*f[1]-(f[0]+f[2])*.5;
   auto cv=[&](I a){return a*span/(a*span+beta_mass);};
   I S=t.mode?I(t.d,t.e):I(cv(t.d).l,cv(t.e).h);
   I delta=zero?I(0):net(X,Z,S).v;
   t.h=(I(max({mid.h,f[0].h,f[2].h}))+delta).h;
   pq.push(t);boxes++;
 };
 for(int j=0;j<m;j++){
    A[j]=make(u,17,j,41);B[j]=make(h,17,j,41);
    for(int k=0;k<16;k++){
      add({j,0,-1+k*.125,-1+(k+1)*.125,0,zero?0.:1.,0});
      add({j,1,-1+k*.125,-1+(k+1)*.125,(I(span)/(I(span)+beta_mass)).l,1,0});
    }
 }
 for(int it=0;it<(zero?0:128000);it++){
   auto l=pq.top();pq.pop();auto h=l;
   if((l.b-l.a)*.1>(l.e-l.d)){l.b=h.a=(l.b+l.a)/2;}
   else l.e=h.d=(l.d+l.e)/2;
   add(l);add(h);
 }
 cout<<setprecision(17)<<margin<<" "<<boxes<<" "<<pq.top().h<<endl;
 return 0;
}
