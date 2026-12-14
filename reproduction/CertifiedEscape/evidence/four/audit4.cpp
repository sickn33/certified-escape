#include "audit4_core.h"
int main(int argc,char** argv){
 if(argc!=2)return 2;
 ifstream u(argv[1]);
 for(double &v:w)if(!(u>>v)||!isfinite(v))return 2;
 string extra;
 if(u>>extra)return 2;
 for(I* k:{&b,&c,&T,&L,&M0,&S0,&E0,&K,&DX,&HH}){
   if(!(cin>>k->l>>k->h)||k->l<=0||k->l>k->h)return 2;
 }
 auto print=[](I p){cout<<" "<<setprecision(17)<<p.l<<" "<<p.h;};
 int rows;if(!(cin>>rows)||rows<1)return 2;
 for(int i=0;i<rows;i++){
    V p;for(auto &h:p){double d;if(!(cin>>d)||!isfinite(d))return 2;h=d;}
    Net n=network(p,true);auto r=rates(p,n);
    cout<<i;print(n.v);for(auto t:n.g)print(t);print(r.coast.v);print(r.full.v);
    for(int k=0;k<4;k++){
       print(n.g[k]);for(int j=0;j<4;j++)print(n.h[j][k]);print(r.coast.g[k]);print(r.full.g[k]);
    }
    cout<<"\n";
 }
 if(cin>>extra)return 2;
 return 0;
}
