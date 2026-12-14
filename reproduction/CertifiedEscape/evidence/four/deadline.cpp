// Four coordinates are r (radial deficit), y (scaled radial momentum), u (scaled compact mass), q (clock).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <limits>
#include <queue>
#include <vector>
using namespace std;
struct I{ double l,h; I(double v=0):l(v),h(v){} I(double a,double b):l(a),h(b){} };
#include "mp.h"
using V=array<I,4>;
using M=array<V,4>;
struct D{
 I v; V g{};
 D(double d=0):v(d){} D(I d):v(d){}
};
D operator+(D a,D b){a.v=a.v+b.v;for(int j=0;j<4;j++)a.g[j]=a.g[j]+b.g[j];return a;}
D operator-(D a,D b){a.v=a.v-b.v;for(int j=0;j<4;j++)a.g[j]=a.g[j]-b.g[j];return a;}
D operator*(D a,D b){D c(a.v*b.v);for(int j=0;j<4;j++)c.g[j]=a.v*b.g[j]+a.g[j]*b.v;return c;}
D operator/(D a,D b){D c(a.v/b.v);for(int j=0;j<4;j++)c.g[j]=(a.g[j]-c.v*b.g[j])/b.v;return c;}
D sq(D a){D c(sq(a.v));for(int j=0;j<4;j++)c.g[j]=I(2)*a.v*a.g[j];return c;}
D rt(D a){D c(rt(a.v));for(int j=0;j<4;j++)c.g[j]=a.g[j]/(2*c.v);return c;}
const V origin={.5,.5,.5,.5};
double w[69];
I b,c,T,L,M0,S0,E0,K,DX,HH;
const I margin=I(1)/1000,pad=I(1)/250;
struct Net{I v;V g{};M h{};};
Net network(V a,bool hessian){
 Net f;
 f.v=E0+4*K*T*a[3]+4*sq(T*a[3])+pad*(1+a[3])+w[68];
 f.g[3]=4*K*T+8*sq(T)*a[3]+pad;f.h[3][3]=8*sq(T);
 for(int k=0;k<4;k++){
   a[k]=a[k]-origin[k];
   f.v=f.v+a[k]*w[64+k];f.g[k]=f.g[k]+w[64+k];
 }
 for(int j=0;j<8;j++){
    if(w[56+j]==0)continue;
    double *u=w+4*j;
    I t=w[32+j];for(int k=0;k<4;k++)t=t+a[k]*u[k];
    I p=th(t),q=th(p*w[40+j]+w[48+j]);
    I d=I(w[40+j])*(1-sq(p)),d1=I(w[56+j])*(1-sq(q))*d,d2=I(-2)*d1*(q*d+p);
    f.v=f.v+q*w[56+j];
    for(int k=0;k<4;k++){
       f.g[k]=f.g[k]+d1*u[k];
       if(hessian)for(int l=0;l<=k;l++)f.h[k][l]=f.h[k][l]+d2*u[k]*u[l];
    }
 }
 for(int k=0;k<4;k++)for(int l=0;l<k;l++)f.h[l][k]=f.h[k][l];
 return f;
}
I meet(I a,I b){I r(max(a.l,b.l),min(a.h,b.h));if(r.l>r.h)abort();return r;}
double absmax(I u){return max(abs(u.l),abs(u.h));}
struct Box{V a;int depth=0;};
V center(const V& a){V p;for(int k=0;k<4;k++)p[k]=(a[k].l+a[k].h)*.5;return p;}
I centered(I v,const V& g,const V& a,const V& m){
 for(int j=0;j<4;j++)v=v+g[j]*(a[j]-m[j]);return v;
}
struct Rate{D coast,full;};
Rate rates(const V& a,const Net& f){
 D R(a[0]),Y(a[1]),U(a[2]),Q(a[3]);
 R.g[0]=1;Y.g[1]=1;U.g[2]=1;Q.g[3]=1;
 D B(f.v);B.g=f.g;
 D g[4];for(int j=0;j<4;j++){g[j].v=f.g[j];g[j].g=f.h[j];}
 D P=Y*D(M0),s=U*D(S0);
 D x2=1-2*D(L)*R-2*D(T)*(1-Q)*P;
 D x=rt(x2),v2=B+2/x;
 D inv=(1-s)/(1-D(I(19)/20)*s);
 D H=D(T/M0)*g[1]-D(sq(T)/L)*(1-Q)*g[0];
 D r0=D(0)-g[3]-H*(B+1/x);
 // Both forms enclose the same radicand. The second keeps the
 // transverse velocity nonnegative on small boxes.
 D rad=D(4*sq(T))*v2-4*D(T)*P*H+x2*sq(H);
 D alt=D(4*sq(T))*(v2-sq(P)/x2)+sq(x*H-2*D(T)*P/x);
 rad.v=meet(rad.v,alt.v);
 D r1=r0+D(b)*(inv*rt(rad)+D(20*T/(c*S0))*sq(1-s)*g[2]);
 D scale=D(T)*rt(v2);
 return {r0/scale,r1/scale};
}
// Enclose the rectangular parameterization of the four-dimensional domain.
V physical(const V& a){
 I q=a[3];
 auto R=[](I q){return sq(1-q)*(1+DX*q);};
 auto U=[](I q){return (1-q)*(1+HH*q);};
 return {a[0]*I(R(q.h).l,R(q.l).h),a[1]*q,a[2]*I(U(q.h).l,U(q.l).h),q};
}
bool regular(const V& a,const Net& f){
 I p=a[1]*M0,x2=1-2*L*a[0]-2*T*(1-a[3])*p;
 if(x2.l<=0||f.v.l<=0)return false;
 return (f.v+2/rt(x2)-sq(p)/x2).l>0;
}
long long tested=0,budget=10000000;
double worst=-1e30,slow=1e30,clearance=1e30,positive=1e30;
void describe(const char *msg,const V& a,I score){
 cout<<msg;for(auto u:a)cout<<' '<<u.l<<' '<<u.h;
 cout<<" rate "<<score.l<<' '<<score.h<<endl;
}
bool verify(Box root,int edge=0,I level=0,I dr=0,I du=0){
 vector<Box> st={root};
 while(!st.empty()){
    Box box=st.back();st.pop_back();
    auto hat=box.a;auto a=edge?hat:physical(hat);
    if(++tested>budget||box.depth>76){describe("UNKNOWN",a,I(0));return false;}
    V m=center(a),mh=center(hat);
    Net F=network(a,!edge),f=network(m,false);
    F.v=meet(F.v,centered(f.v,F.g,a,m));
    double score[4]={},failed=-1;
    auto weights=[&](V g,double scale=1.){
        for(int k=0;k<4;k++){
            double w=(hat[k].h-hat[k].l);
            double f=edge||k==3?1:k==0?1.12*(1-hat[3].l)*(1-hat[3].l):k==1?hat[3].h:1.12*(1-hat[3].l);
            double influence=absmax(g[k])*f;
            if(!edge&&k==3)influence+=2.5*hat[0].h*absmax(g[0])*(1-hat[3].l)+hat[1].h*absmax(g[1])+1.2*hat[2].h*absmax(g[2]);
            score[k]=max(score[k],scale*influence*w);
        }
    };
    if(edge){
        I fm=f.v-level-m[0]*dr-m[2]*du;
        V dg=F.g;dg[0]=dg[0]-dr;dg[2]=dg[2]-du;
        I diff=meet(F.v-level-a[0]*dr-a[2]*du,centered(fm,dg,a,m));
        if(diff.l>0){clearance=min(clearance,diff.l);continue;}
        if(fm.h<0){describe("EDGE_WITNESS",m,fm);return false;}
        weights(dg);
    }else{
        for(int j=0;j<4;j++) F.g[j]=meet(F.g[j],centered(f.g[j],F.h[j],a,m));
        if(!regular(a,F)){weights(F.g);for(int j=0;j<4;j++)score[j]+=(hat[j].h-hat[j].l);}
        else if(F.g[3].l<=0){weights(F.h[3]);}
        else{
            Rate r=rates(a,F),rc=rates(m,f);
            I v0=meet(r.coast.v,centered(rc.coast.v,r.coast.g,a,m));
            I v1=meet(r.full.v,centered(rc.full.v,r.full.g,a,m));
            double top=max(v0.h,v1.h);
            if(top < -margin.h){
                worst=max(worst,top);slow=min(slow,F.g[3].l);positive=min(positive,F.v.l);
                continue;
            }
            if(max(rc.coast.v.l,rc.full.v.l)>-margin.l){
               auto pt=physical(mh);auto point=rates(pt,network(pt,true));
               if(point.coast.v.l> -margin.l){describe("COAST_WITNESS",mh,point.coast.v);return false;}
               if(point.full.v.l> -margin.l){describe("THRUST_WITNESS",mh,point.full.v);return false;}
            }
            if(v0.h>=-margin.h)weights(r.coast.g);
            if(v1.h>=-margin.h)weights(r.full.g);
        }
    }
    int axis=-1;
    for(int k=0;k<4;k++){
       if(!(hat[k].l<mh[k].l&&mh[k].l<hat[k].h))continue;
       double q=(box.depth%12==11)?(hat[k].h-hat[k].l):score[k];
       if(q>failed){axis=k;failed=q;}
    }
    if(axis<0){describe("INDISTINCT",a,I(0));return false;}
    Box l=box,h=box;l.depth++;h.depth++;
    l.a[axis].h=h.a[axis].l=mh[axis].l;
    st.push_back(h);st.push_back(l);
 }
 return true;
}
struct Terminal{
 I z;double val;
 bool operator<(const Terminal& a)const{return val<a.val;}
};
bool terminal(int num,int den){
 if(num!=den)return false;
 priority_queue<Terminal> queue;
 I X=0,Q=1;
 long long count=0;double witness=-1e30;
 auto add=[&](I z){
    V t={X,z,0,Q};
    auto f=network(t,false);
    V p=center(t);
    for(int j=0;j<2;j++)p[j]=f.g[j].l>=0?t[j].h:f.g[j].h<=0?t[j].l:p[j].l;
    p[3]=Q;
    auto v=network(p,false);
    // The terminal trace has r=0 and q=1.
    // Variation in x,z only, with the same exact q on the two sides.
    I upper=v.v+f.g[0]*(X-p[0])+f.g[1]*(z-p[1]);
    queue.push({z,min(f.v.h,upper.h)});count++;
    V exact={0,p[1],0,Q};
    witness=max(witness,network(exact,false).v.l);
 };
 for(int k=0;k<8;k++)add(I(.125*k,.125*(k+1)));
 for(int it=0;it<160&&queue.top().val-witness>1e-11;it++){
    I z=queue.top().z;queue.pop();
    double d=(z.l+z.h)/2;
    if(!(z.l<d&&d<z.h)){add(z);break;}
    add(I(z.l,d));add(I(d,z.h));
 }
 if(witness>queue.top().val)return false;
 cout<<"TERMINAL "<<num<<" "<<den<<" "<<count<<" "<<witness<<" "<<queue.top().val<<endl;
 return true;
}
int main(int argc,char**argv){
 if(argc<3)return 2;
 cout<<setprecision(17);
 ifstream input(argv[1]);
 for(double& v:w)if(!(input>>v)||!isfinite(v)||abs(v)>100)return 2;
 string extra;if(input>>extra)return 2;
 double bl,bh,cl,ch;
 if(!(cin>>bl>>bh>>cl>>ch)||!(bl>0&&bl<=bh&&cl>0&&cl<=ch))return 2;
 b=I(bl,bh);c=I(cl,ch);
 for(I* k:{&T,&L,&M0,&S0,&E0,&K,&DX,&HH}){
   if(!(cin>>k->l>>k->h)||!isfinite(k->h)||!(k->h>=k->l&&k->l>0))return 2;
 }
 if(!(DX.h<1&&HH.h<1&&S0.h<1&&T.h<.2))return 2;
 string cmd=argv[2];
 if(cmd=="terminal"){
    if(argc!=4)return 2;
    int file=stoi(argv[3]);
    if(file<0||file>25)return 2;
    return terminal(file,25)?0:3;
 }
 if(cmd=="point"){
    V p;for(auto& i:p){double d;if(!(cin>>d)||!isfinite(d))return 2;i=d;}
    Net n=network(p,true);auto r=rates(p,n);
    cout<<"POINT "<<n.v.l<<" "<<n.v.h;
    for(auto g:n.g)cout<<" "<<g.l<<" "<<g.h;
    cout<<" "<<r.coast.v.l<<" "<<r.coast.v.h<<" "<<r.full.v.l<<" "<<r.full.v.h<<endl;return 0;
 }
 if(cmd=="edges"){
    int rows;if(!(cin>>rows)||rows!=256)return 2;
    for(int k=0;k<rows;k++){
      int type;double lo,hi,bound,dr,du;
      if(!(cin>>type>>lo>>hi>>bound>>dr>>du)||!isfinite(bound)||!isfinite(dr)||!isfinite(du)||!(lo<=hi)||type!=0)return 2;
      if(!verify({{I(lo,hi),I(0),I(0,1),0}},1,bound,dr,du))return 3;
    }
    if(cin>>extra)return 2;
    cout<<"EDGES "<<tested<<" "<<clearance<<endl;
    return 0;
 }
 if(cmd!="hjb"||argc!=5)return 2;
 int left=stoi(argv[3]),right=stoi(argv[4]);
 if(left<0||left>=right||right>64)return 2;
 if(getenv("NODE_CAP"))budget=stoll(getenv("NODE_CAP"));
 for(int k=left;k<right;k++){
    int i=k/8,j=k%8;
    Box root{{I(i*.125,(i+1)*.125),I(0,1),I(0,1),I(j*.125,(j+1)*.125)}};
    if(!verify(root))return 3;
 }
 cout<<"HJB4 "<<left<<" "<<right<<" "<<tested<<" "<<worst<<" "<<slow<<" "<<positive<<endl;
}
