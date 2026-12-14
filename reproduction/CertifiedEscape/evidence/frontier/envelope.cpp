// Uniform secant in speed for every terminal mass represented by m.
#define main inner_main
#include "check.cpp"
#undef main
#include "patch.h"
static const I R=I(6578137)/1000*(I(1405636266673127.)*10+7)/I(100000000000000.);
static const I mu=I(39860044)/100;
struct Test{
 I offset,A,K,top;
 I dx,h,r,z0,dz,corner[4];
 Poly U,V;
 long long count=0,passed=0;
 double worst=-1e30;
 bool prove(double a,double b,double s,double t,int depth){
    if(depth>70||++count>500000)return false;
    I Zeta(a,b),W(s,t),M=W*top,D=(M+offset)/h;
    I Z=z0+(1+Zeta)*dz/2;
    auto compact=[](I x){return x/(x+beta_mass);};
    I l=compact(top*s+offset),u=compact(top*t+offset),S(l.l,u.h);
    auto F=field(U,r,Zeta,dx,dz),G=field(V,r,Zeta,dx,dz);
    N B=net(1,Z,S);
    auto Q=patch<I>(corner,r,Zeta,D,0,dx,dz,h);
    I gz=(F.uz+D*(G.uz-F.uz)+B.z-Q.z)*dz/2;
    I gm=((G.u-F.u)/h+B.s*sq(1-S)/beta_mass-Q.n
        +2*(A-K*M)*K*R/(1000000*mu))*top;
    auto point=[](I range,I slope){
      if(slope.l>=0)return range.h;
      if(slope.h<=0)return range.l;
      return (range.h+range.l)*.5;
    };
    I v=point(Zeta,gz),w=point(W,gm),m=w*top,d=(m+offset)/h;
    I z=z0+(1+v)*dz/2;
    I f=field(U,r,v,dx,dz).u,g=field(V,r,v,dx,dz).u;
    I limit=f+d*(g-f)+net(1,z,compact(m+offset)).v-patch<I>(corner,r,v,d,0,dx,dz,h).v
          -sq(A-K*m)*R/(1000000*mu);
    I p=(Zeta-v)*gz,q=(W-w)*gm;
    double bound=(limit+p+q).h;
    if(bound<0){
      ++passed;worst=max(worst,bound);return true;
    }
    if(limit.l>0){
      cerr<<setprecision(16)<<"VIOLATION "<<z.l<<" "<<m.l<<" "<<limit.l<<endl;return false;
    }
    if(p.h>q.h){
       double mid=(a+b)*.5;
       return mid>a&&mid<b&&prove(a,mid,s,t,depth+1)&&prove(mid,b,s,t,depth+1);
    }
    double mid=(s+t)*.5;
    return mid>s&&mid<t&&prove(a,b,s,mid,depth+1)&&prove(a,b,mid,t,depth+1);
 }
};
int main(int argc,char **argv){
 if(argc!=7)return 2;
 readnet(argv[1]);if(zero)return 2;
 PatchData pd;pd.load(argv[2]);
 int n,m;double h,bl,bh,cl,ch;cin>>n>>m>>h>>bl>>bh>>cl>>ch;
 if(!cin||n!=18||m!=20||h!=.1)return 2;
 vector<double>x(n+1),z(m+1),u(37*41),v(u.size());
 for(auto p:{&x,&z,&u,&v})for(auto&f:*p)cin>>f;
 if(!cin||z[10]!=0||z[20]!=1||x[17]>=1||x[18]<=1)return 2;
 Test T;
 int k=positive_arg(argv[3]),upper=positive_arg(argv[4]),slope=positive_arg(argv[5]),maxppm=positive_arg(argv[6]);
 if(k<0||k>250||upper<1600000||upper>2000000||slope<0||slope>5000||maxppm<1||maxppm>5600)return 2;
 T.offset=I(k)/1000000;T.A=I(upper)/1000;T.K=I(slope);T.top=I(maxppm)/1000000;
 T.h=I(h);T.dx=I(x[18])-x[17];T.r=2*(I(1)-x[17])/T.dx-1;
 if(!(((T.offset+T.top)/T.h-I(3)/50).h<0&&(T.A-T.K*T.top).l>0))return 2;
 for(int j=10;j<20;j++){
    T.z0=z[j];T.dz=I(z[j+1])-z[j];if(T.dz.l<=0)return 2;
    T.U=make(u,17,j,41);T.V=make(v,17,j,41);
    pd.cell(T.corner,17,j);
    if(!T.prove(-1,1,0,1,0)){cerr<<"UNPROVED "<<j<<" "<<T.count<<endl;return 3;}
 }
 if(T.count+10!=2*T.passed||!(T.worst<0))return 3;
 cout<<setprecision(17)<<"ENVELOPE "<<k<<" "<<upper<<" "<<slope<<" "<<maxppm<<" "<<T.count<<" "<<T.passed<<" "<<T.worst<<endl;
 return 0;
}
