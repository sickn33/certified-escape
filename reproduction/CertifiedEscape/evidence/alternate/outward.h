// Optional cross-check of the differential sweep. No calls to the MPFR kernel.
#include <cfloat>
#include <cfenv>
#include <cstdint>
#include <cstring>
#include "anchors.h"
#ifdef __FAST_MATH__
#error Fast math is incompatible with outward arithmetic
#endif
static_assert(FLT_EVAL_METHOD==0 && FLT_RADIX==2 && sizeof(double)==8);
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
static_assert(numeric_limits<double>::has_denorm==denorm_present);
static bool environment_ok(){
    volatile double half=0.5,tiny=numeric_limits<double>::denorm_min();
    volatile double normal=numeric_limits<double>::min();
    volatile double one=1.,half_ulp=0x1p-53;
    return fegetround()==FE_TONEAREST && one+half_ulp==1. &&
           tiny+tiny>tiny && normal*half>0. && tiny*half==0. &&
           nextafter(0.,1.)==tiny && nextafter(1.,0.)==1.-0x1p-53;
}
inline double below(double x){
    double t=nextafter(x,-numeric_limits<double>::infinity());
    if(!isfinite(t))exit(9);
    return t;
}
inline double above(double x){
    double t=nextafter(x,numeric_limits<double>::infinity());
    if(!isfinite(t))exit(9);
    return t;
}
inline I operator+(I a,I b){
    return {below(a.l+b.l),above(a.h+b.h)};
}
inline I operator-(I a,I b){
    return {below(a.l-b.h),above(a.h-b.l)};
}
inline I corners(double p,double q,double r,double s){
    return {below(min(min(p,q),min(r,s))),above(max(max(p,q),max(r,s)))};
}
inline I operator*(I a,I b){
    if((a.l==0.&&a.h==0.)||(b.l==0.&&b.h==0.))return I(0.);
    return corners(a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h);
}
inline I operator/(I a,I b){
    if(!(b.l>0.))exit(9);
    return corners(a.l/b.l,a.l/b.h,a.h/b.l,a.h/b.h);
}
inline I sq(I x){
    double l=x.l*x.l,h=x.h*x.h;
    return {x.l<=0 && x.h>=0?0.:max(0.,below(min(l,h))),above(max(l,h))};
}
// The candidate from sqrt must pass both squared comparisons on a normalized input.
template<bool U> inline double root_end(double x){
    if(x==0.)return 0.;
    if(!(x>0.)||!isfinite(x))exit(9);
    int k;
    double m=frexp(x,&k);
    if(k%2){m*=2.;--k;}
    double w=sqrt(m);
    for(int it=0;it<10;++it){
        if(w<=0.)exit(9);
        if(U ? below(w*w)>=m : above(w*w)<=m)return ldexp(w,k/2);
        w=U?above(w):below(w);
    }
    exit(9);
}
inline I rt(I x){return {root_end<false>(x.l),root_end<true>(x.h)};}
// Odd symmetry, exact dyadic reduction, and a short polynomial for the remainder.
template<bool U> inline double positive_tanh(double x){
    if(!(x>=0.))exit(9);
    if(x>=20.)return U?1.:anchors[10240].lo;
    int j=static_cast<int>(512.*x);
    double r=x-j/512.;
    if(!(r>=0. && r<1./512.))exit(9);
    double a=U?anchors[j].hi:anchors[j].lo;
    if(r==0.)return a;
    // r-r^3/3 <= tanh(r) <= r-r^3/3+2r^5/15.
    double y;
    if constexpr(U){
        double r2=above(r*r),r2lo=max(0.,below(r*r));
        double r3lo=max(0.,below(r2lo*r));
        double corr=above(above(above(r2*r2)*(2.*r))/15.);
        y=above(above(r-below(r3lo/3.))+corr);
        return min(1.,above(above(a+y)/below(1.+below(a*y))));
    }else{
        double r2=above(r*r),r3=above(r2*r);
        y=max(0.,below(r-above(r3/3.)));
        return max(0.,below(below(a+y)/above(1.+above(a*y))));
    }
}
template<bool U> inline double end_th(double x){
    return x<0.?-positive_tanh<!U>(-x):positive_tanh<U>(x);
}
inline I th(I x){return {end_th<false>(x.l),end_th<true>(x.h)};}
