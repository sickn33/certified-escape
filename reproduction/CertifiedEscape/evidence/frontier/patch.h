#include <fstream>
const I over=I(250)/1000000;
struct PatchData{
 I v[19][21];
 void load(const char *file){
   std::ifstream in(file);
   long long value;
   for(int i=12;i<=18;i++)for(int j=11;j<=18;j++){
     if(!(in>>value)||value<0||value>100000)exit(2);
     if((i==12||j==11||j==18)&&value!=0)exit(2);
     v[i][j]=I(double(value))/1000000;
   }
   std::string extra;
   if(in>>extra)exit(2);
 }
 void cell(I a[4],int i,int j)const{
   a[0]=v[i][j];a[1]=v[i][j+1];a[2]=v[i+1][j];a[3]=v[i+1][j+1];
 }
};
template<class T> struct Change{T v,x,z,n;};
template<class T> Change<T> patch(const I a[4],T u,T v,T d,int tail,I dx,I dz,I h){
 T l=(1+u)/2,r=(1+v)/2;
 T v0=T(a[0])*(1-r)+T(a[1])*r,v1=T(a[2])*(1-r)+T(a[3])*r;
 T q=v0*(1-l)+v1*l;
 T zx=(v1-v0)/T(dx),zz=(T(a[1]-a[0])*(1-l)+T(a[3]-a[2])*l)/T(dz);
 T f=tail?T(I(37)/11)*(T(.5)-d):1+8*d;
 T fd=tail?T(I(-37)/11):T(8);
 return {q*f,zx*f,zz*f,q*fd/T(h)};
}
int positive_arg(const char *s){
 if(!*s)exit(2);
 int v=0;
 for(;*s;++s){
    if(*s<'0'||*s>'9'||v>9999999)exit(2);
    v=v*10+(*s-'0');
 }
 return v;
}
