// Independent MPFR contact test for the five smooth members of a clipped piecewise-affine correction.
#define CURVATURE
#define main unused_base_main
#include "check.cpp"
#undef main
#include <array>
struct Face { I q,dx,dz,dn; };
const I cap=I(45)/10000;
array<Face,5> tent(I x,I z,I m){
 I a=I(7)/100,l=I(38)/1000,r=I(22)/100,h=I(1);
 return {{{(x-I(85)/100)*a,a,0,0},
          {(z-I(1)/4)*l,0,l,0},
          {(I(71)/100-z)*r,0,I(-1)*r,0},
          {(I(1)/80-m)*h,0,0,I(-1)*h},
          {cap,0,0,0}}};
}
static I neg(I a){return I(0)-a;}
struct Test{
 I x0,z0,dx,dz,h,b,c;
 Poly A,D;
 long long count=0,live=0,outside=0;
 double R=-1e30,L=1e30;
 double lim;
 bool prove(Box v){
   if(++count>2000000||v.depth>64)return false;
   I a(v.a,v.b),t(v.t,v.u),d(v.d,v.e);
   I x=x0+(a+1)*dx/2,z=z0+(t+1)*dz/2,m=d*h;
   auto parts=tent(x,z,m);
   double smallest=cap.h;
   for(auto &f:parts)smallest=min(smallest,f.q.h);
   if(smallest<0){outside++;return true;}
   double mid[3]={(v.a+v.b)/2,(v.t+v.u)/2,(v.d+v.e)/2};
   I lo[3]={a,t,d}, width[3]={a-mid[0],t-mid[1],d-mid[2]};
   const I ap=mid[0],tp=mid[1],dp=mid[2];
   I xc=x0+(ap+1)*dx/2,zc=z0+(tp+1)*dz/2,mc=dp*h;
   auto center=tent(xc,zc,mc);
   auto coord=[&](I tau){I mass=tau*h;return mass/(mass+beta_mass);};
   I sc=coord(dp),S=I(coord(d.l).l,coord(d.h).h);
   I scale[3]={dx/2,dz/2,h*sq(1-S)/beta_mass};
   auto fc=field(A,ap,tp,dx,dz),dc=field(D,ap,tp,dx,dz);
   N yc=net(xc,zc,sc);
   J aa=J::variable(a.l,a.h,0),tt=J::variable(t.l,t.h,1),dd=J::variable(d.l,d.h,2);
   J X=J(x0)+(aa+1)*J(dx)/2,Z=J(z0)+(tt+1)*J(dz)/2;
   J n=1+J(h)*dd,Y,Gx,Gz,Gn;
   JF F=jf(A,aa,tt,dx,dz),G=jf(D,aa,tt,dx,dz);
   neural_jet(x,z,S,scale,Y,Gx,Gz,Gn);
   Y=Y+F.u+dd*G.u+2/X;
   Gx=Gx+F.ux+dd*G.ux;Gz=Gz+F.uz+dd*G.uz;
   Gn=Gn+G.u/J(h);
   I cy=yc.v+fc.u+dp*dc.u+2/xc,cx=yc.x+fc.ux+dp*dc.ux,cz=yc.z+fc.uz+dp*dc.uz;
   I cn=yc.s*sq(1-sc)/beta_mass+dc.u/h;
   bool all=true;
   double val=-1e30,low=1e30,score[3]={0,0,0};
   for(int k=0;k<5;k++){
     Face f=parts[k];
     if(f.q.l>smallest||f.q.h<0)continue;
     J q(f.q);q.g[0]=f.dx*dx/2;q.g[1]=f.dz*dz/2;q.g[2]=f.dn*h;
     J V=Y-q,P=1-jsq(Z),zx=Gx-J(f.dx),zz=Gz-J(f.dz),nn=Gn-J(f.dn);
     I v0=cy-center[k].q,p0=1-sq(zc),fx=cx-f.dx,fz=cz-f.dz,fn=cn-f.dn;
     if(V.v.l<=0||v0.l<=0){all=false;break;}
     low=min(low,V.v.l);
     J A0=J(0)-Z*zx-P*zz*(1/X-1/(jsq(X)*V));
     J A1=A0+J(b)*(jrt(4+P*jsq(zz/V))/n+nn/(J(c)*jrt(V)));
     I a0=neg(zc*fx)-p0*fz*(1/xc-1/(sq(xc)*v0));
     I a1=a0+b*(rt(4+p0*sq(fz/v0))/(1+mc)+fn/(c*rt(v0)));
     for(int mode=0;mode<2;mode++){
       J r=mode?A1:A0;I vc=mode?a1:a0;
       bool here=center[k].q.l>=0;
       for(int u=0;u<5;u++)if(k!=u&&center[k].q.h>center[u].q.l)here=false;
       if(here&&vc.l>lim){
         cerr<<"BAD "<<k<<" "<<mode<<" "<<xc.l<<" "<<zc.l<<" "<<mc.l<<" "<<vc.l<<endl;return false;
       }
       I mean=vc;
       double weight[3];
       for(int i=0;i<3;i++){I s=width[i]*r.g[i];mean=mean+s;weight[i]=max(abs(s.l),abs(s.h));}
       double bound=min(r.v.h,mean.h);
       if(!(bound<lim)){
        all=false;
        for(int i=0;i<3;i++)score[i]=max(score[i],weight[i]);
       }
       val=max(val,bound);
     }
   }
   if(all){
     if(low==1e30||val==-1e30)return false;
     live++;L=min(L,low);R=max(R,val);
     return true;
   }
   int axis=0;
   if(v.depth%8==7||*max_element(score,score+3)==0){
       for(int i=0;i<3;i++)score[i]=(lo[i].h-lo[i].l)*(i==2?8:.5);
   }
   for(int i=1;i<3;i++)if(score[i]>score[axis])axis=i;
   if(!(lo[axis].l<mid[axis]&&mid[axis]<lo[axis].h))return false;
   Box a1=v,a2=v;a1.depth=a2.depth=v.depth+1;
   if(!axis)a1.b=a2.a=mid[0];
   else if(axis==1)a1.u=a2.t=mid[1];
   else a1.e=a2.d=mid[2];
   return prove(a1)&&prove(a2);
 }
};
int main(int argc,char**argv){
 if(argc!=3)return 2;
 readnet(argv[1]);if(zero)return 2;
 int sigma=stoi(argv[2]);if(sigma!=0&&sigma!=1)return 2;
 int n,m;double h,bl,bh,cl,ch;cin>>n>>m>>h>>bl>>bh>>cl>>ch;
 if(!cin||n!=18||m!=20||h!=.1||!(bl>0&&bh>=bl&&cl>0&&ch>=cl))return 2;
 vector<double>x(n+1),z(m+1),u(37*41),v(u.size());
 for(auto p:{&x,&z,&u,&v})for(auto&f:*p)cin>>f;
 if(!cin||!(I(h).l>(I(1)/10).l&&h*.125>=(I(1)/80).h))return 2;
 Test T;T.h=h;T.b=I(bl,bh);T.c=I(cl,ch);T.lim=(I(-sigma)/1000).l;
 int roots=0;
 for(int i=0;i<n;++i)for(int j=0;j<m;++j){
   T.x0=x[i];T.z0=z[j];T.dx=I(x[i+1])-x[i];T.dz=I(z[j+1])-z[j];
   if(T.dx.l<=0||T.dz.l<=0)return 2;
   T.A=make(u,i,j,41);T.D=make(v,i,j,41);
   for(int k=0;k<3;k++)for(int l=0;l<3;l++)T.D.p[k][l]=T.D.p[k][l]-T.A.p[k][l];
   roots++;
   if(!T.prove({-1,1,-1,1,0,.125,0})){cerr<<"UNPROVED "<<i<<" "<<j<<" "<<T.count<<endl;return 3;}
 }
 if(T.live<=0||2*(T.live+T.outside)!=T.count+roots||!(T.R<T.lim&&T.L>0))return 3;
 cout<<setprecision(17)<<"TENT "<<sigma<<" "<<roots<<" "<<T.count<<" "<<T.live<<" "<<T.outside<<" "<<T.L<<" "<<T.R<<endl;
 return 0;
}
