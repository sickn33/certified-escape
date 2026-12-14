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
