#define main original_main
#include "check.cpp"
#undef main
#include "gain.h"
I hull(I a,I b){return {min(a.l,b.l),max(a.h,b.h)};}
long long boxes=0;
double vy=1e9,da=1e9,db=1e9,rate=0;
struct Strip {
 Poly A,B,H;I x0,z0,dx,dz,b,c,h;
 bool prove(I p,I q,I s,int d=0){
  boxes++;
  if(d>45||boxes>1000000){cerr<<"box "<<p.l<<" "<<q.l<<" "<<s.l<<endl;return false;}
  I X=x0+(p+1)*.5*dx,Z=z0+(q+1)*.5*dz;
  Z=I(max(0.,Z.l),min(1.,Z.h));
  F f=field(A,p,q,dx,dz),g=field(B,p,q,dx,dz);
  N y=net(X,Z,s);
  auto weight=[&](double v){if(v==1)return I(1);I w=beta_mass*v/((1-I(v))*h);return I(min(w.l,1.),min(w.h,1.));};
  I shift(weight(s.l).l,weight(s.h).h);
  I hinge=h/(h+beta_mass);
  F e=field(H,p,q,dx,dz);
  auto meet=[](I x,I z){I u(max(x.l,z.l),min(x.h,z.h));if(u.l>u.h)abort();return u;};
  I Y=meet(hull(f.u,g.u),f.u+shift*e.u)+y.v+2/X;
  I G=meet(hull(f.uz,g.uz),f.uz+shift*e.uz)+y.z;
  I J=(s.l>hinge.h?I(0):s.h<hinge.l?e.u/h:hull(0,e.u/h))+y.s*sq(1-s)/beta_mass;
  bool passed=true;
  double bv=1e9,ba=1e9,bb=1e9,br=0;
  for(int mode=0;mode<2;mode++){
    if(mode ? Z.h<join.l : Z.l>join.h)continue;
    I t=mode ? I(max(Z.l,join.l),Z.h) : I(Z.l,min(Z.h,join.h));
    I slope=mode ? second : first, off=mode ? intercept : I(0);
    I profile=off+slope*t;
    I V=Y-I(0,gain.h)*X*profile,D=G-I(0,gain.h)*X*slope;
    I A1=slope*Y-profile*G;
    I A2=2*V+sq(X)*b*I(min(0.,D.l),0);
    if(!(V.l>0&&A1.l>0&&A2.l>0)){passed=false;break;}
    I pos(0,max(0.,J.h));
    I low=1+sq(X)*b*I(min(0.,D.l),0)/(2*V);
    I R=slope+off*t-(1-sq(t))*A1*low/(X*sq(V))+b*X*profile*pos/(2*c*V*rt(V));
    if((R*gain).h>=(I(1)/1000).l){passed=false;break;}
    bv=min(bv,V.l);ba=min(ba,A1.l);bb=min(bb,A2.l);br=max(br,R.h);
  }
  if(passed){vy=min(vy,bv);da=min(da,ba);db=min(db,bb);rate=max(rate,br);return true;}
  I *cut=&s;
  if((p.h-p.l)*dx.h>=(q.h-q.l)*dz.h&&(p.h-p.l)*dx.h>.12*(s.h-s.l))cut=&p;
  else if((q.h-q.l)*dz.h>.12*(s.h-s.l))cut=&q;
  double m=(cut->l+cut->h)/2;
  if(!(cut->l<m&&m<cut->h))return false;
  double old=cut->h;cut->h=m;
  if(!prove(p,q,s,d+1))return false;
  cut->l=m;cut->h=old;
  return prove(p,q,s,d+1);
 }
};
int main(int argc,char**argv){
 if(argc!=2)return 2;
 readnet(argv[1]);if(zero)return 2;
 int n,m;double span,bl,bh,cl,ch;cin>>n>>m>>span>>bl>>bh>>cl>>ch;
 if(!cin||n!=18||m!=20||!(span>0&&bl>0&&cl>0&&bh>=bl&&ch>=cl))return 2;
 vector<double>x(n+1),z(m+1),u((2*n+1)*(2*m+1)),h(u.size());
 for(auto p:{&x,&z,&u,&h})for(auto&v:*p)cin>>v;
 if(!cin||z[10]!=0||z[20]!=1)return 2;
 for(int i=0;i<18;i++)for(int j=10;j<20;j++){
   Strip a;a.A=make(u,i,j,41);a.B=make(h,i,j,41);
   for(int k=0;k<3;k++)for(int l=0;l<3;l++)a.H.p[k][l]=a.B.p[k][l]-a.A.p[k][l];
   a.x0=x[i];a.z0=z[j];a.dx=I(x[i+1])-x[i];a.dz=I(z[j+1])-z[j];a.b=I(bl,bh);a.c=I(cl,ch);a.h=span;
   if(!a.prove(I(-1,1),I(-1,1),I(0,1))){cerr<<"UNPROVED "<<i<<" "<<j<<" "<<boxes<<endl;return 3;}
 }
 cout<<setprecision(17)<<"STRIP "<<boxes<<" "<<vy<<" "<<da<<" "<<db<<" "<<rate<<" "<<(gain*I(rate)).h<<endl;
}
