#include <mpfr.h>
struct Scratch{
 mpfr_t a,b,c;
 Scratch(){mpfr_init2(a,53);mpfr_init2(b,53);mpfr_init2(c,53);}
 ~Scratch(){mpfr_clears(a,b,c,(mpfr_ptr)0);}
};
static thread_local Scratch mpr;
template<char op> inline double bound(double x,double y,mpfr_rnd_t r){
 auto &m=mpr;
 mpfr_set_d(m.a,x,MPFR_RNDN);mpfr_set_d(m.b,y,MPFR_RNDN);
 if constexpr(op=='+')mpfr_add(m.c,m.a,m.b,r);
 if constexpr(op=='-')mpfr_sub(m.c,m.a,m.b,r);
 if constexpr(op=='*')mpfr_mul(m.c,m.a,m.b,r);
 if constexpr(op=='/')mpfr_div(m.c,m.a,m.b,r);
 if constexpr(op=='r')mpfr_sqrt(m.c,m.a,r);
 if constexpr(op=='t')mpfr_tanh(m.c,m.a,r);
 double v=mpfr_get_d(m.c,r);if(!isfinite(v))abort();return v;
}
#define LO(o,x,y) bound<o>(x,y,MPFR_RNDD)
#define HI(o,x,y) bound<o>(x,y,MPFR_RNDU)
I operator+(I a,I b){return {LO('+',a.l,b.l),HI('+',a.h,b.h)};}
I operator-(I a,I b){return {LO('-',a.l,b.h),HI('-',a.h,b.l)};}
I operator*(I a,I b){
 double x=a.l,y=a.h,z=b.l,w=b.h;
 if(x>=0){
 if(z>=0)return {LO('*',x,z),HI('*',y,w)};
 if(w<=0)return {LO('*',y,z),HI('*',x,w)};
 return {LO('*',y,z),HI('*',y,w)};}
 if(y<=0){
 if(z>=0)return {LO('*',x,w),HI('*',y,z)};
 if(w<=0)return {LO('*',y,w),HI('*',x,z)};
 return {LO('*',x,w),HI('*',x,z)};}
 if(z>=0)return {LO('*',x,w),HI('*',y,w)};
 if(w<=0)return {LO('*',y,z),HI('*',x,z)};
 return {min(LO('*',x,w),LO('*',y,z)),max(HI('*',x,z),HI('*',y,w))};
}
I operator/(I a,I b){if(b.l<=0)abort();return a*I(LO('/',1,b.h),HI('/',1,b.l));}
I sq(I a){double u=(a.l<=0&&a.h>=0)?0:min(abs(a.l),abs(a.h)),v=max(abs(a.l),abs(a.h));return {LO('*',u,u),HI('*',v,v)};}
I rt(I a){if(a.l<0)abort();return {LO('r',a.l,0),HI('r',a.h,0)};}
I th(I a){return {LO('t',a.l,0),HI('t',a.h,0)};}
