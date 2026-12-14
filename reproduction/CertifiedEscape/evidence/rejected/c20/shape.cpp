// Coupled angular and mass comparison. All bounds use directed MPFR operations.
#include <cmath>
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <array>
#include <cstdlib>
using namespace std;
struct I {double l,h; I(double x=0):l(x),h(x){} I(double x,double y):l(x),h(y){} };
#include "mp.h"
const I L=I(1000003)/1000000, dstar=I(12)/25;
I b,c,h;
struct J {
 I v,x,y;
 J(double p=0):v(p){}
 J(I p,I d=0,I e=0):v(p),x(d),y(e){}
};
J operator+(J a,J d){return J(a.v+d.v,a.x+d.x,a.y+d.y);}
J operator-(J a,J d){return J(a.v-d.v,a.x-d.x,a.y-d.y);}
J operator*(J a,J d){return J(a.v*d.v,a.x*d.v+a.v*d.x,a.y*d.v+a.v*d.y);}
J operator/(J a,J d){I w=a.v/d.v;return J(w,(a.x-w*d.x)/d.v,(a.y-w*d.y)/d.v);}
J sq(J a){return J(sq(a.v),I(2)*a.v*a.x,I(2)*a.v*a.y);}
J rt(J a){I w=rt(a.v);return J(w,a.x/(2*w),a.y/(2*w));}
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
template<class T> T extra1(T t,T q){
 T s1=2*t,s2=s1*s1,s3=s1*s2,s4=s2*s2,s5=s2*s3;
 T q1=q,q2=q1*q1,q3=q1*q2,q4=q2*q2,q5=q2*q3,q7=q3*q4,q8=q4*q4,q9=q4*q5;
 T r1=1-q,r2=r1*r1,r3=r1*r2,r4=r2*r2,r5=r2*r3,r7=r3*r4,r8=r4*r4,r9=r4*r5;
 T u1=1-2*t,u2=u1*u1,u3=u1*u2,u4=u2*u2,u5=u2*u3;
 return (T(0)+r9*u5*136908.0-s1*r9*u4*684540.0+q1*r8*u5*1432944.0-s1*q1*r8*u4*7164720.0+q7*r2*u5*2137536.0-s1*q7*r2*u4*10687680.0+q8*r1*u5*6354180.0-s1*q8*r1*u4*31770900.0+s1*q5*r4*u4*32417280.0-s2*q5*r4*u3*64834560.0+s2*q1*r8*u3*14848920.0-s3*q1*r8*u2*14848920.0+s2*q2*r7*u3*8061120.0-s3*q2*r7*u2*8061120.0+s3*q9*u2*12782040.0-s4*q9*u1*6391020.0+s4*q8*r1*u1*74853720.0-s5*q8*r1*14970744.0+s4*q9*u1*8533980.0-s5*q9*1706796.0+s5*q8*r1*8518176.0)/1000000;
}
template<class T> T bend_t(T t,T q){
 T s=2*t,s2=s*s,s4=s2*s2,q2=q*q,q4=q2*q2;
 return q*(34+136*t)/200 + (q4*q2*q)*(70*q+(96*s2*s+1320*s4*s)*(1-q))/100+extra1(t,q);
}
template<class T> T extra2(T t,T q){
 T s1=2*t,s2=s1*s1,s3=s1*s2,s4=s2*s2,s5=s2*s3,s6=s3*s3;
 T q1=q,q2=q1*q1,q3=q1*q2,q4=q2*q2,q5=q2*q3,q6=q3*q3,q7=q3*q4,q8=q4*q4;
 T r1=1-q,r2=r1*r1,r3=r1*r2,r4=r2*r2,r6=r3*r3,r7=r3*r4,r8=r4*r4;
 T u1=1-2*t,u2=u1*u1,u3=u1*u2,u4=u2*u2,u5=u2*u3;
 return (T(0)-s1*r8*u5*616086.0+s1*r8*u5*716472.0-s1*q1*r7*u5*5731776.0+s1*q6*r2*u5*7481376.0-s1*q7*r1*u5*2137536.0+s1*q7*r1*u5*25416720.0-s1*q8*u5*3177090.0+s2*q4*r4*u4*40521600.0-s2*q5*r3*u4*32417280.0+s3*r8*u3*2474820.0-s3*q1*r7*u3*19798560.0+s3*q1*r7*u3*2687040.0-s3*q2*r6*u3*9404640.0+s4*q8*u2*14379795.0+s5*q7*r1*u1*59882976.0-s5*q8*u1*7485372.0+s5*q8*u1*7680582.0+s6*q7*r1*5678784.0-s6*q8*709848.0)/1000000;
}
template<class T> T bend_q(T t,T q){
 T s=2*t,s2=s*s,s4=s2*s2,s6=s4*s2,q2=q*q,q4=q2*q2;
 return (14+t*(34+68*t)+6*q)/200 + (q4*q2)*(280*s*q+(12*s4+110*s6)*(7-8*q))/100+extra2(t,q);
}
template<class T> T factor(T t,T q){
 return (1008+t*(250+t*(1900*t-560))+q*(110+t*(800-225*t)+q*(200-150*t-120*q)))/1000;
}
template<class T> array<T,4> rates(T v,T q,bool outer){
 T t=sq(v)/2,y=1-t,u=v*rt(y/2),F=T(1)/(1-sq(t));
 T D=factor(t,q);
 T Dt=(250+t*(5700*t-1120)+q*(800-450*t-150*q))/1000;
 T Dq=(110+t*(800-225*t)+q*(400-300*t-360*q))/1000;
 T Z=(3*y-t)*D+2*t*y*(Dt+(outer?T(0):2*t*F*q*Dq));
 T K=bend(t,q);
 T Kt=bend_t(t,q),Kq=bend_q(t,q);
 T V=(1-q)*(1-t*y*K*q);
 T B=1+t*y*((1-2*q)*K+q*(1-q)*Kq);
 T g=1-(1-q)*(2*K+t*(1-sq(t))*Kt+2*sq(t)*q*Kq)+2*sq(t)*q*K;
 T P=2*t*F*q/T(sq(L));
 array<T,4> result;
 for(int k=0;k<2;k++){
   I n=1+h*(k?dstar:I(0)),a=k?I(147)/10000:I(171)/10000,m=k?I(147)/5200:I(1)/200;
   T thrust=T(b/n),Y=(thrust+(T(50)+21*t)/100000-a*u*D)*y+V/T(sq(L));
   T C=T(b/c)*rt(T(2*L)/Y);
   T loss=T(a)*Z-y*C*(T(b/sq(n))-T(m/h)*u*D);
   if(!outer){
     T W=B+T(sq(L)*a)*y*u*Dq;
     loss=loss+2*F*q*u/T(sq(L))*(2*thrust*y*sq(W)/(Y*(1+rt(1+P*y*sq(W)/Y)))-g);
   }
   result[2*k]=loss;
   result[2*k+1]=y*C*T(2*b*h/(sq(n)*n))-T(m)*Z;
 }
 return result;
}
long long visits=0;
double minrate=1e6;
bool check(I v,I q,bool out,int depth=0){
 if(depth>40 || ++visits>2000000)return false;
 double s=(v.l+v.h)*.5,p=(q.l+q.h)*.5;
 auto mid=rates(I(s),I(p),out);
 auto box=rates(J(v,1,0),J(q,0,1),out);
 double worst=-1e30;
 for(int i=0;i<4;i++){
    auto a=box[i];
    double r=min(a.v.h,(mid[i]+(v-s)*a.x+(q-p)*a.y).h);
    worst=max(worst,r);
    if(mid[i].l>=0){cerr<<"point "<<out<<" "<<i<<" "<<s<<" "<<p<<" "<<mid[i].l<<endl;return false;}
 }
 if(worst<0){minrate=min(minrate,-worst);return true;}
 if(v.h-v.l>=q.h-q.l)
   return check(I(v.l,s),q,out,depth+1)&&check(I(s,v.h),q,out,depth+1);
 return check(v,I(q.l,p),out,depth+1)&&check(v,I(p,q.h),out,depth+1);
}
bool simple(){
 for(int i=0;i<128;i++)for(int j=0;j<128;j++){
    I t=I(i,i+1)/256,q=I(j,j+1)/128;
    I D=factor(t,q);
    I Dt=(250+t*(5700*t-1120)+q*(800-450*t-150*q))/1000;
    I Dq=(110+t*(800-225*t)+q*(400-300*t-360*q))/1000;
    if(!(D.l>=1 && D.h<1.75 && Dt.l>0 && Dt.h<1.6 && Dq.l>0 && Dq.h<.52))return false;
 }
 for(int j=0;j<128;j++){
    I q=I(j,j+1)/128,D=factor(I(.5),q);
    I J=b/c*rt(2*sq(L)*L/(2-q));
    auto test=[&](I d,I a,I m){return (J*(b*(1-2*h*d)-m/h*.5*D)-2*a*D).l>0;};
    if(!test(0,I(171)/10000,I(1)/200)||!test(dstar,I(147)/10000,I(1)/200)||
       !test(dstar,I(147)/10000,I(147)/5200)||!test(1,0,I(147)/5200))return false;
 }
 return true;
}
// Between the two caps, w=1/2 is fixed while Q continues to vary with t.
bool transition(){
 const int N=128;
 double lower=1e6;
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    I t=I(1)/2+I(i,i+1)*7/(50*N),q=I(j,j+1)/N,y=1-t,w=.5;
    I F=I(1)/(1-sq(t)),P=2*t*F*q/sq(L);
    I K=bend(w,q),Kq=bend_q(w,q);
    I V=(1-q)*(1-t*y*K*q);
    I B=1+t*y*((1-2*q)*K+q*(1-q)*Kq);
    I g=1-(1-q)*(2*K+2*sq(t)*q*Kq)+2*sq(t)*q*K;
    I Z=2*y+V/sq(L);
    I J=4*y*sq(B+I(45)/10000)/((I(119)/120)*Z*(1+rt(1+P*y*sq(B)/Z)));
    if(B.l<=0||(g-J).l<=0){cerr<<"angular "<<i<<" "<<j<<" "<<(g-J).l<<endl;return false;}
    I D=factor(w,q),Dq=(110+w*(800-225*w)+q*(400-300*w-360*q))/1000;
    I H=(3-t/y)*D+4*sq(t)*F*q*Dq;
    I C=b/c*rt(2*sq(L)*L/(2-q));
    auto test=[&](I d,I a,I m){I gap=C*(b*(1-2*h*d)-m*D/(2*h))-a*H;lower=min(lower,gap.l);return gap.l>0;};
    if(!test(0,I(171)/10000,I(1)/200)||!test(dstar,I(147)/10000,I(1)/200)||
       !test(dstar,I(147)/10000,I(147)/5200)||!test(1,0,I(147)/5200)){
       cerr<<"mass "<<i<<" "<<j<<" "<<lower<<endl;return false;
    }
 }
 return true;
}
int main(){
 int nx,nz;double span,b0,b1,c0,c1;
 if(!(cin>>nx>>nz>>span>>b0>>b1>>c0>>c1) || nx!=18||nz!=20||!(span>0&&b1>=b0&&b0>0&&c1>=c0&&c0>0))return 2;
 b=I(b0,b1);c=I(c0,c1);h=span;
 if(!simple()||!transition()){cerr<<"simple failed"<<endl;return 3;}
 // A coarse partition keeps denominators positive even before the first Taylor test.
 for(int i=0;i<8;i++){
   I x=I(i,i+1)/8;
   if(!check(x,1,true))return 4;
   for(int j=0;j<8;j++)if(!check(x,I(j,j+1)/8,false))return 5;
 }
 cout<<setprecision(17)<<"SHAPE "<<visits<<" "<<minrate<<endl;
}
