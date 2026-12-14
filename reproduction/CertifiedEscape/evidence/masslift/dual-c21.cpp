#define CURVATURE
// Build with -ffp-contract=off and without fast-math. Endpoints enclose each primitive operation.
#include <cmath>
#include <iostream>
#include <iomanip>
#include <vector>
#include <algorithm>
#include <limits>
#include <cstdlib>
using namespace std;
struct I{ double l,h; I(double v=0):l(v),h(v){} I(double a,double b):l(a),h(b){} };
#include "mp.h"
struct Poly{ I p[3][3]; };
struct F{I u,ux,uz;};
F field(const Poly& p,I a,I t,I dx,I dz){
  I f[3],df[3];
  for(int k=0;k<3;k++){f[k]=(p.p[k][2]*t+p.p[k][1])*t+p.p[k][0];df[k]=2*p.p[k][2]*t+p.p[k][1];}
  return {(f[2]*a+f[1])*a+f[0],(2*f[2]*a+f[1])*2/dx,((df[2]*a+df[1])*a+df[0])*2/dz};
}
Poly make(const vector<double>& V,int i,int j,int cols){
  I tmp[3][3];Poly c;
  for(int k=0;k<3;k++){
    I a=V[(2*i+k)*cols+2*j],b=V[(2*i+k)*cols+2*j+1],d=V[(2*i+k)*cols+2*j+2];
    tmp[k][0]=b;tmp[k][1]=(d-a)*.5;tmp[k][2]=(a+d)*.5-b;
  }
  for(int l=0;l<3;l++){c.p[0][l]=tmp[1][l];c.p[1][l]=(tmp[2][l]-tmp[0][l])*.5;c.p[2][l]=(tmp[0][l]+tmp[2][l])*.5-tmp[1][l];}
  return c;
}

struct J{
 I v,g[3];
 J(double n=0):v(n){} J(I v):v(v){}
 static J variable(double l,double h,int k){J out(I(l,h));out.g[k]=1;return out;}
};
J operator+(const J&a,const J&b){J c(a.v+b.v);for(int i=0;i<3;i++)c.g[i]=a.g[i]+b.g[i];return c;}
J operator-(const J&a,const J&b){J c(a.v-b.v);for(int i=0;i<3;i++)c.g[i]=a.g[i]-b.g[i];return c;}
J operator*(const J&a,const J&b){J c(a.v*b.v);for(int i=0;i<3;i++)c.g[i]=a.g[i]*b.v+a.v*b.g[i];return c;}
J operator/(const J&a,const J&b){J c(a.v/b.v);for(int i=0;i<3;i++)c.g[i]=(a.g[i]-c.v*b.g[i])/b.v;return c;}
J jsq(const J&a){J c(sq(a.v));for(int i=0;i<3;i++)c.g[i]=I(2)*a.v*a.g[i];return c;}
J jrt(const J&a){J c(rt(a.v));for(int i=0;i<3;i++)c.g[i]=a.g[i]/(I(2)*c.v);return c;}
struct JF{J u,ux,uz;};
JF jf(const Poly&p,J a,J t,I dx,I dz){
 J f[3],df[3];for(int k=0;k<3;k++){f[k]=(J(p.p[k][2])*t+p.p[k][1])*t+p.p[k][0];df[k]=J(I(2)*p.p[k][2])*t+p.p[k][1];}
 return {(f[2]*a+f[1])*a+f[0],(J(2)*f[2]*a+f[1])*2/J(dx),((df[2]*a+df[1])*a+df[0])*2/J(dz)};
}

#include "neural.h"
#ifdef CURVATURE
#include "curvature.h"
#endif
struct Box{double a,b,t,u,d,e;int depth;};
template<class T> T extra0(T t,T q){
 T s1=2*t,s2=s1*s1,s3=s1*s2,s4=s2*s2,s5=s2*s3,s6=s3*s3;
 T q1=q,q2=q1*q1,q3=q1*q2,q4=q2*q2,q5=q2*q3,q7=q3*q4,q8=q4*q4,q9=q4*q5;
 T r1=1-q,r2=r1*r1,r3=r1*r2,r4=r2*r2,r5=r2*r3,r7=r3*r4,r8=r4*r4,r9=r4*r5;
 T u1=1-2*t,u2=u1*u1,u3=u1*u2,u4=u2*u2,u5=u2*u3;
 return (T(0)+s1*r9*u5*68454.0+s1*q1*r8*u5*716472.0+s1*q7*r2*u5*1068768.0+s1*q8*r1*u5*3177090.0+s2*q5*r4*u4*8104320.0+s3*q1*r8*u3*2474820.0+s3*q2*r7*u3*1343520.0+s4*q9*u2*1597755.0+s5*q8*r1*u1*7485372.0+s5*q9*u1*853398.0+s6*q8*r1*709848.0)/1000000;
}
template<class T> T bend(T t,T q){
 T s=2*t,s2=s*s,s4=s2*s2,s6=s4*s2,q2=q*q,q4=q2*q2;
 return (32+q*(14+t*(34+68*t)+3*q))/200 + (q4*q2*q)*(35*s*q+(12*s4+110*s6)*(1-q))/100+extra0(t,q);
}
template<class T> T factor(T t,T q){
 return (1008+t*(250+t*(1900*t-560))+q*(110+t*(800-225*t)+q*(200-150*t-120*q)))/1000;
}
const I outer=I(1000003)/1000000, padding=I(1)/2000;

// Independent inward comparison for u <= 4/5. Inputs are exact rational
// multiples of the integers in the centered array. q is clipped at 13/20.
template<class T> T localA(T U,T V,T D){
 static const double centered[112]={172035259875457,-13603832971563,-19946029080837,-10389110622945,110915732185353,-4444592005683,923987059371,4243950111279,-16521268826457,7094695750875,-1784781225315,-7347612228015,-396685477153,2166137925891,-1741194669843,-2098320370911,186304309252026,11653015557258,16526155900302,10037677808142,215272410620778,-3706646768118,4115312913006,4876638773886,-6974713853802,-11018892457674,3576750784290,10192764587634,776260245030,-6071785805898,-774082720638,5806758986754,111297268149795,6784219894455,1782783423585,-1936467770955,135570094354035,14251999727655,-5362576164135,-16240815390915,9147981663045,-3853111980375,699639182775,5388295588875,-4264238554635,4287715918425,2304823845375,-1237611625245,9970254014300,-2979152485860,-2400635644140,-1844026004940,34355941980,-6779006977860,-2325653875980,7631674940340,-1703029163580,10987811311140,-7051574851380,-7809795843060,410452740420,46365963982980,-4189068503700,-43978993967220,-17928534449865,326919817395,2949800850765,-2665161385575,-21923642910465,-12440554206165,1923160148685,16770467964825,3134688473025,-1352103387075,2486849555835,-3726427258665,3457669550265,-40093080193755,6166842062715,29365124417655,1915302497610,-700310624454,-902369089026,1593545744862,2808937264986,1938798209754,1330418071422,-3169678792914,-1862708245434,-8336862540090,5474468107890,4427278684002,-2674704612234,-37177396894170,3903554016306,34648396969746,1251079203333,-1288033254879,-2801137749897,3143475291443,221718772773,6272667542529,1781323684623,-10774739836965,-5556282688653,3773527185375,-1624064652783,-403789565139,-2867109063469,34179222428511,-7768299432135,-24550023818075};
 struct Matrix{
   I c[112];
   Matrix(){
      for(int i=0;i<112;++i)c[i]=I(centered[i])/4096000000000000.;
   }
 };
 static const Matrix M;
 T a(0);
 for(int i=6;i>=0;--i){
    T b(0);
    for(int j=3;j>=0;--j){
       int k=16*i+4*j;
       T f=((T(M.c[k+3])*D+T(M.c[k+2]))*D+T(M.c[k+1]))*D+T(M.c[k]);
       b=j==3?f:b*V+f;
    }
    a=i==6?b:a*U+b;
 }
 return a;
}
template<class T> T localh(T u,T q,T y,T d,T acc,T span){
 T A=localA(5*u/2-1,40*q/13-1,2*d-1);
 return acc/(1+span*d)+T(I(5001)/10000000)+((1-q)*y-u*A)/(T(sq(outer))*y*y);
}
template<class T> T focalA(T U,T V,T D){
 static const double sharper[112]={171926262138393,-13626193959621,-20097544236933,-10124822118047,112005066578523,-6403084058979,814828764969,5242170873807,-17725665950457,13566578807853,-3309955411851,-11085835513689,-2254517403307,9630519187707,-1586078397897,-7890072149175,185679465854082,9956215866222,15522242643990,13597280649594,211658521095270,-2219648020542,19460195222130,-8276268375450,203257662030,-29846684083086,-14020903719558,39053534228550,12450983555178,-30338708293602,-38288052626274,55670872579674,112699099290135,510512458005,-7931405930715,12507364998495,119800101206205,40047952428315,59803692805935,-86763623274135,-4737299754375,28196876786355,-29853652267845,16053092077545,11092672966275,30519894903165,-130873800750975,83689358479695,19824201178780,16457114970180,-23850995340300,-13519978027860,25775268726900,-79914470150340,39593686936860,19589891339700,-56592582648060,65548675418940,40824891508140,-51929777087340,-72872817439700,205097040174660,-1537886717820,-138802028849780,-22712812292985,55453975111845,-7135793761275,-47068557067425,54417949906005,-237464958093165,-44152944479865,206856346020705,20701232328825,-158821422845805,90303761415915,57576774257145,-100779087007845,17517360561525,222195227961465,-130043971516185,-36009855083550,29224286470350,1707366875382,9642365657946,13003475517990,-44490417459966,-15200527471758,44372652641766,66788074340910,-122990487291054,24909352794,54248850516006,21505105980138,-57655729014498,4539456838494,36288333842586,-24407359225719,-2424221876661,-4947151381221,35384579460769,-32567998752429,103513683731445,21197642302305,-92489096937177,2900819126343,78483112765389,-25674048042075,-66258478417353,53342359237453,51929157537363,-127817164698609,15955654959169};
 struct Matrix{
   I c[112];
   Matrix(){
      for(int i=0;i<112;++i)c[i]=I(sharper[i])/4096000000000000.;
   }
 };
 static const Matrix M;
 T a(0);
 for(int i=6;i>=0;--i){
    T b(0);
    for(int j=3;j>=0;--j){
       int k=16*i+4*j;
       T f=((T(M.c[k+3])*D+T(M.c[k+2]))*D+T(M.c[k+1]))*D+T(M.c[k]);
       b=j==3?f:b*V+f;
    }
    a=i==6?b:a*U+b;
 }
 return a;
}
template<class T> T focalh(T u,T q,T y,T d,T acc,T span){
 T A=focalA(5*u/2-1,40*q/13-1,2*d-1);
 return acc/(1+span*d)+T(I(5001)/10000000)+((1-q)*y-u*A)/(T(sq(outer))*y*y);
}
const I localstart=outer*9/25;
long long dominated_boxes=0;
struct Check{
 bool local_ready=false; I localmid,focusmid;
 I fmid,gmid;
 int state=0; // 1 analytic branch, -1 raw branch, 0 undecided
 void classify(I X,I Z,I Y,I d){
   local_ready=false; state=0;
   if(Z.l>=0){state=-1;return;}
   if(Z.h>=0)return;
   I r=outer-X;
   I a0=I(171)/10000-d/200,a1=I(147)*(1-d)/5200;
   I amp=I(min(a0.l,a1.l),min(a0.h,a1.h));
   I portion=r*X/sq(outer);

   I F=sq(outer)/(X*(2*outer-X));
   I cut=I(625)/369;
   F=I(min(F.l,cut.l),min(F.h,cut.h));
   I Q=sq(X)*(1-sq(Z))*Y*F/outer;
   I t0=r/outer;t0=I(min(.5,t0.l),min(.5,t0.h));
   I qclip=I(min(1.,Q.l),min(1.,Q.h));
   I K=bend(t0,qclip);
   I A=acc/(1+d*span)+padding+(r/outer)*21/100000-amp*rt(portion)*factor(t0,qclip);
   I f=Y*sq(Z)-2*r*A;
   I eta=K*portion;
   I rest=1-Q;rest=I(max(0.,rest.l),max(0.,rest.h));
   I g=f-2*r*rest*(1-eta*qclip)/(outer*X);
   fmid=f;gmid=g;
   if(min(f.l,g.l)>0) state=1;
   else if(min(f.h,g.h)<=0) state=-1;
   if(X.l>=localstart.h && Y.l>0){
      I u=rt(r/outer),q=sq(X)*(1-sq(Z))*Y/outer;
      const I clip=I(13)/20;
      q=I(min(q.l,clip.l),min(q.h,clip.h));
      local_ready=true; localmid=Y*sq(Z)-2*r*localh(u,q,X/outer,d,acc,span);
      if(localmid.l>0)state=1;
      else if(state==-1 && localmid.h>0)state=0;
      focusmid=Y*sq(Z)-2*r*focalh(u,q,X/outer,d,acc,span);
      if(focusmid.l>0)state=1;
      else if(state==-1 && focusmid.h>0)state=0;
   }
 }
 Poly base,diff;I x0,z0,dx,dz,span,acc,exh;long long count=0; int bad=0;
 N fixed; bool reuse=false;
 I eval(Box v,int mode){
   I a(v.a,v.b),t(v.t,v.u),d(v.d,v.e);
   I X=x0+(a+1)*.5*dx,Z=z0+(t+1)*.5*dz;
   F f=field(base,a,t,dx,dz),h=field(diff,a,t,dx,dz);
   I U=f.u+d*h.u,ux=f.ux+d*h.ux,uz=f.uz+d*h.uz,w=U+2/X;
   I inv=I(1)/(1+d*span),ds=0;
   if(!zero){
     I mass=d*span;
     if(mode>=2){inv=d/(1+span);d=1;U=f.u+h.u;ux=f.ux+h.ux;uz=f.uz+h.uz;}
     I S=mode>=2?I(1)-beta_mass*inv/(1-(1-beta_mass)*inv):mass/(mass+beta_mass);
     S.l=max(0.,S.l);S.h=min(1.,S.h);
     N y;
     if(!reuse){
       // monotonic endpoint evaluation
       auto sc=[&](I a){
         I m=a*span;I b=a/(1+span);
         return mode>=2?I(1)-beta_mass*b/(1-(1-beta_mass)*b):m/(m+beta_mass);
       };
       I l=sc(v.d),h=sc(v.e);
       S=I(max(0.,min(l.l,h.l)),min(1.,max(l.h,h.h)));
       fixed=net(X,Z,S);fixed.s=fixed.s*sq(1-S)/beta_mass;
     }
     y=fixed;w=U+y.v+2/X;ux=ux+y.x;uz=uz+y.z;ds=y.s;
   }
   classify(X,Z,w,d);
   if(w.l<=0)return {-INFINITY,INFINITY};
   I sn=1-sq(Z);sn.l=max(0.,sn.l);sn.h=min(1.,sn.h);
   I drift=I(0)-ux*Z-uz*sn*((X*w-1)/(sq(X)*w));
   if(mode==0||mode==3)return drift;
   if(!zero)return drift+acc*(rt(4+sq(uz/w)*sn)*inv+((mode==1?h.u/span:I(0))+ds)/(exh*rt(w)));
   I force=rt(4+sq(uz/w)*sn)/(1+d*span);
   if(mode==1)force=force+h.u/(span*exh*rt(w));
   return drift+acc*force;
 }
 // Split the variable that minimizes the largest enclosure of the two child boxes.
 bool verify(int i,int j,int mode){
   vector<Box> st={{-1,1,-1,1,0,1,0}};
   if(mode==2&&zero)st[0].d=1;
   while(!st.empty()){
     reuse=false;Box v=st.back();st.pop_back();I r=eval(v,mode);count++;
     int box_state=state;
     if(state==1){dominated_boxes++;continue;}
     if(r.h<limit)continue;
     double ac=(v.a+v.b)/2,tc=(v.t+v.u)/2,dc=(v.d+v.e)/2;
     Box center{ac,ac,tc,tc,dc,dc,v.depth};
#ifndef CURVATURE
     reuse=true;
#endif
     I mid=eval(center,mode);
     if(((r.l>limit||mid.l>limit)&&state==-1)||v.depth>80){
       cout<<"FAIL "<<i<<" "<<j<<" "<<mode<<" "<<(ac+1)/2<<" "<<(tc+1)/2<<" "<<dc<<" "<<mid.l<<"\n";return false;
     }
     bool used_dual=false;
     int axis=0; double width[3]={v.b-v.a,v.u-v.t,v.e-v.d};
     J aa=J::variable(v.a,v.b,0),tt=J::variable(v.t,v.u,1),dd=J::variable(v.d,v.e,2);
     J X=J(x0)+(aa+1)*.5*J(dx),Z=J(z0)+(tt+1)*.5*J(dz);
     JF ff=jf(base,aa,tt,dx,dz),hh=jf(diff,aa,tt,dx,dz);
     J dd0=dd;
     if(mode>=2&&!zero)dd=J(1);
     J w=ff.u+dd*hh.u+2/X;
     J extra,ex,ez,es;
     if(!zero){
       I m=dd.v*span,inv=dd0.v/(1+span);
       I S=mode>=2?I(1)-beta_mass*inv/(1-(1-beta_mass)*inv):m/(m+beta_mass);
       S.l=max(0.,S.l);S.h=min(1.,S.h);
#ifdef CURVATURE
       auto sc=[&](I a){
         I m=a*span;I b=a/(1+span);
         return mode>=2?I(1)-beta_mass*b/(1-(1-beta_mass)*b):m/(m+beta_mass);
       };
       I sl=sc(v.d),sh=sc(v.e);
       S=I(max(0.,min(sl.l,sh.l)),min(1.,max(sl.h,sh.h)));
       I slope=mode>=2?I(-1)*beta_mass/((1+span)*sq(1-(1-beta_mass)*inv)):span*sq(1-S)/beta_mass;
       I scale[]={dx*.5,dz*.5,slope};
       neural_jet(X.v,Z.v,S,scale,extra,ex,ez,es);
#else
       N n=fixed;
       extra=J(n.v);ex=J(n.x);ez=J(n.z);es=J(n.s);
#endif
       w=w+extra;
     }
     if(w.v.l>0){
       J ux=ff.ux+dd*hh.ux,uz=ff.uz+dd*hh.uz,sn=1-jsq(Z);
       if(!zero){ux=ux+ex;uz=uz+ez;}
       sn.v.l=max(0.,sn.v.l);sn.v.h=min(1.,sn.v.h);
       J rhs=J(0)-ux*Z-uz*sn*((X*w-1)/(jsq(X)*w));
       if(mode!=0&&mode!=3){
         J force=jrt(4+jsq(uz/w)*sn)/(1+dd*J(span));
         if(mode==1)force=force+hh.u/(J(span)*J(exh)*jrt(w));
         if(!zero){
           J inv=mode>=2?dd0/(1+J(span)):J(1)/(1+dd*J(span));
           force=jrt(4+jsq(uz/w)*sn)*inv+((mode==1?hh.u/J(span):J(0))+es)/(J(exh)*jrt(w));
         }
         rhs=rhs+J(acc)*force;
       }
       I centered=mid;
       double largest=-1;
       const double mids[]={ac,tc,dc}, lows[]={v.a,v.t,v.d}, highs[]={v.b,v.u,v.e};
       for(int k=0;k<3;k++){
         I off=I(lows[k],highs[k])-mids[k];centered=centered+rhs.g[k]*off;
         double influence=max(abs(rhs.g[k].l),abs(rhs.g[k].h))*width[k];
         if(width[k]>0 && influence>largest){axis=k;largest=influence;}
       }
       if(centered.h<limit)continue;
       // If f<=0, then R <= R-lambda*f for every nonnegative lambda.
       // Likewise for g. We need both implications, on every mixed box.
       if(box_state==0 && Z.v.h<0 && !zero){
          J gap=J(outer)-X;
          J A=J(acc)/(1+dd*J(span))+J(padding);
          auto maxzero=[](J a){
             if(a.v.h<=0)return J(0);
             if(a.v.l<0){
                a.v.l=0;
                for(I& p:a.g)p=I(min(0.,p.l),max(0.,p.h));
             }
             return a;
          };
          J portion=gap*X/J(sq(outer));
          J a0=J(I(171)/10000)-dd/200,a1=J(147)*(1-dd)/5200;
          J amp=a0-maxzero(a0-a1);
          J F=J(1);
          F=J(sq(outer))/(X*(J(2)*J(outer)-X));
          I cut=I(625)/369;
          if(F.v.l>=cut.h)F=J(cut);
          else if(F.v.h>=cut.l){
             F.v=I(min(F.v.l,cut.l),min(F.v.h,cut.h));
             for(I& p:F.g)p=I(min(0.,p.l),max(0.,p.h));
          }
          J Q=jsq(X)*sn*w*F/J(outer);
          J t0=J(.5)-maxzero(J(.5)-gap/J(outer));
          J qclip=1-maxzero(1-Q);
          J K=bend(t0,qclip);
          A=A+(gap/J(outer))*21/100000-amp*jrt(portion)*factor(t0,qclip);
          J f=jsq(Z)*w-2*gap*A;
          J eta=K*portion;
          J g=f-2*gap*maxzero(1-Q)*(1-eta*qclip)/(J(outer)*X);
          auto avg=[](I p){return (p.l+p.h)*.5;};
          auto relax=[&](J v, I vm){
             I vc=vm;
             for(int k=0;k<3;k++)vc=vc+(I(lows[k],highs[k])-mids[k])*v.g[k];
             if(v.v.l>0||vc.l>0)return true;
             if(vc.h<=0)return false;
             for(int h=0;h<3;h++){
                double den=avg(v.g[h]);
                if(den==0)continue;
                double l=avg(rhs.g[h])/den;
                if(!(l>0 && l<=1e8))continue;
                I dt=mid-l*vm;
                for(int k=0;k<3;k++)
                   dt=dt+(I(lows[k],highs[k])-mids[k])*(rhs.g[k]-l*v.g[k]);
                if(dt.h<limit)return true;
             }
             return false;
          };
          if(relax(f,fmid)&&relax(g,gmid)){dominated_boxes++;continue;}
          if(X.v.l>=localstart.h && w.v.l>0 && local_ready){
             J hj=jsq(X)*sn*w/J(outer);
             J qlim=J(I(13)/20);
             J qt=qlim-maxzero(qlim-hj);
             J value=jsq(Z)*w-2*gap*localh(jrt(gap/J(outer)),qt,X/J(outer),dd,J(acc),J(span));
             if(relax(value,localmid)){dominated_boxes++;continue;}
             J focal=jsq(Z)*w-2*gap*focalh(jrt(gap/J(outer)),qt,X/J(outer),dd,J(acc),J(span));
             if(relax(focal,focusmid)){dominated_boxes++;continue;}
          }
          used_dual=true;
          double best=-1;
          for(int k=0;k<3;k++){
             auto norm=[&](I q){return max(abs(q.l),abs(q.h));};
             double value=width[k]*(norm(rhs.g[k])+norm(f.g[k])+norm(g.g[k]));
             if(value>best && width[k]>0){best=value;axis=k;}
          }
       }
     }else axis=width[0]>=width[1]?0:1;
     if(!zero){
       // fixed interval encloses all neural choices. Split also when neural uncertainty dominates.
       double scale[3]={dx.h*.5,dz.h*.5,mode>=2?0.25:1.0};
       double score=0;int pick=axis;
       for(int k=0;k<3;k++)if(width[k]*scale[k]>score){score=width[k]*scale[k];pick=k;}
       if((!used_dual&&mid.h>=limit)||v.depth%9==8)axis=pick;
     }
     if(count>30000000){cout<<"UNKNOWN budget\n";return false;}
     Box bestl=v,besth=v;bestl.depth=besth.depth=v.depth+1;
     if(axis==0){bestl.b=ac;besth.a=ac;}else if(axis==1){bestl.u=tc;besth.t=tc;}else{bestl.e=dc;besth.d=dc;}
     st.push_back(besth);st.push_back(bestl);
   }
   return true;
 }
};
int main(int argc,char**argv){
 if(argc<5)return 2;
 readnet(argv[3]);if(atoi(argv[4]))limit=-HI('/',1,1000);
 int n,m;double span,bl,bh,cl,ch;cin>>n>>m>>span>>bl>>bh>>cl>>ch;
 vector<double>x(n+1),z(m+1),u((2*n+1)*(2*m+1)),h(u.size());for(auto p:{&x,&z,&u,&h})for(auto&v:*p)cin>>v;
 if(!cin||n!=18||m!=20)return 2;
 int i0=argc>1?atoi(argv[1]):0,i1=argc>2?atoi(argv[2]):n;long long ct=0;int bad=0;
 if(i0<0||i1>n||i0>=i1)return 2;
 cout<<setprecision(17);
 if(argc==6){
    ifstream f(argv[5]);int i,j,mode;double a,t,d;int seen=0;
    while(f>>i>>j>>mode>>a>>t>>d){
      if(i<0||i>=n||j<0||j>=m||mode<0||mode>3||!(a>=0&&a<=1&&t>=0&&t<=1&&d>=0&&d<=1))return 2;
      seen++;
      Check ck;ck.base=make(u,i,j,2*m+1);ck.diff=make(h,i,j,2*m+1);
      for(int k=0;k<3;k++)for(int l=0;l<3;l++)ck.diff.p[k][l]=ck.diff.p[k][l]-ck.base.p[k][l];
      ck.x0=x[i];ck.z0=z[j];ck.dx=I(x[i+1])-x[i];ck.dz=I(z[j+1])-z[j];ck.span=span;ck.acc=I(bl,bh);ck.exh=I(cl,ch);
      if(zero&&mode>=2){if(mode==3)mode=0;d=1;}
      double r=2*a-1,v=2*t-1;
      I R=ck.eval({r,r,v,v,d,d,0},mode);
      if(getenv("LOGCAP"))cout<<"STATE "<<ck.state<<" "<<R.l<<" "<<R.h<<"\n";
      if(ck.state==-1&&R.l>limit)cout<<"WITNESS "<<i<<" "<<j<<" "<<mode<<" "<<r<<" "<<v<<" "<<d<<" "<<R.l<<" "<<R.h<<"\n";
    }
    cout<<"PROBES "<<seen<<"\n";return 3;
 }
 for(int i=i0;i<i1;i++)for(int j=0;j<m;j++){
   Check ck;ck.base=make(u,i,j,2*m+1);ck.diff=make(h,i,j,2*m+1);
   for(int k=0;k<3;k++)for(int l=0;l<3;l++)ck.diff.p[k][l]=ck.diff.p[k][l]-ck.base.p[k][l];
   ck.x0=x[i];ck.z0=z[j];ck.dx=I(x[i+1])-x[i];ck.dz=I(z[j+1])-z[j];ck.span=span;ck.acc=I(bl,bh);ck.exh=I(cl,ch);
   for(int mode=0;mode<(zero?3:4);mode++)if(!ck.verify(i,j,mode))bad++;
   ct+=ck.count;
   if(getenv("TRACE"))cerr<<i<<" "<<j<<" "<<ck.count<<" "<<bad<<endl;
   if(bad>0)return 4;
 }
 if(getenv("COUNTCAP"))cerr<<"DOMINATED "<<dominated_boxes<<endl;
 cout<<"TOTAL "<<i0<<" "<<i1<<" "<<ct<<" "<<bad<<endl;
 return 0;
}
