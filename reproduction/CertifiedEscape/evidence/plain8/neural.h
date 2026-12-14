#include <fstream>
struct N{I v,x,z,s;};
double wgt[113];bool zero=true;
void readnet(const char* file){
 ifstream f(file);
 for(double &a:wgt)if(!(f>>a)||!isfinite(a)||abs(a)>100)exit(2);
 string extra;if(f>>extra)exit(2);
 for(int i=104;i<113;i++)if(wgt[i]!=0)zero=false;
}
N act(N p){
 I a=th(p.v),d=1-sq(a);d.l=max(0.,d.l);
 return {a,p.x*d,p.z*d,p.s*d};
}
N layer(N *a,int i,double b){
 N r{b,0,0,0};
 for(int j=0;j<8;j++){
    I v=wgt[i+j];r.v=r.v+v*a[j].v;r.x=r.x+v*a[j].x;r.z=r.z+v*a[j].z;r.s=r.s+v*a[j].s;
 }
 return r;
}
N net(I X,I Z,I S){
 N u[8],v[8];
 for(int i=0;i<8;i++){
   double *p=wgt+3*i;
   u[i]=act({p[0]*X+p[1]*Z+p[2]*S+wgt[24+i],p[0],p[1],p[2]});
 }
 for(int i=0;i<8;i++)v[i]=act(layer(u,32+8*i,wgt[96+i]));
 return layer(v,104,wgt[112]);
}
const I beta_mass=I(1)/20;
double limit=0;
