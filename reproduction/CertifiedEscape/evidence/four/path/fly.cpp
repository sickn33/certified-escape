#include <cmath>
#include <algorithm>
using std::max;using std::min;
extern "C" int run(double *a,double *out,int N,double T,double b,double c,double nf){
 // The two arcs have separate thrust directions. Angles are quintic Bezier curves.
 double x=.99999999,p=0,w=a[0],xlo=1,xhi=x,ratio=100;
 for(int k=0;k<2;k++){
    double D=k?T:a[1],h=D/N;
    double *A=a+2+k*6;
    for(int i=0;i<N;i++){
        double xp=0,pp=0,wp=0,sx=0,sp=0,sw=0;
        for(int step=0;step<4;step++){
            double f=step==0?0:(step==3?1:.5),z=(i+f)/N;
            double X=x+h*f*xp,P=p+h*f*pp,W=w+h*f*wp;
            if(!(X>.02&&X<4&&std::abs(P)<25&&std::abs(W)<25))return 1;
            double v=1-z,angle=A[0]*v*v*v*v*v+5*A[1]*z*v*v*v*v+10*A[2]*z*z*v*v*v+
                10*A[3]*z*z*z*v*v+5*A[4]*z*z*z*z*v+A[5]*z*z*z*z*z;
            double mag=b/(nf+b*(D*(1-z)+(k?0:T))/c);
            xp=P;pp=W*W/X-1/(X*X)-mag*std::cos(angle);wp=-P*W/X+mag*std::sin(angle);
            double f2=(step==0||step==3)?1:2;
            sx+=f2*xp;sp+=f2*pp;sw+=f2*wp;
        }
        x+=h*sx/6;p+=h*sp/6;w+=h*sw/6;
        xlo=min(xlo,x);
        if(k==0||i<N-1)xhi=max(xhi,x);
        if((i+1)%(N/8)==0)out[6+8*k+8*(i+1)/N-1]=p;
        if(!k&&i<N-1)ratio=min(ratio,-p/(h*(i+1)*(N-1-i)/N));
        if(k)ratio=min(ratio,p/(h*(i+1)));
    }
    if(!k){out[0]=p;out[1]=x;}
 }
 out[2]=x;out[3]=p;out[4]=w;out[5]=p*p+w*w-2;
 out[22]=xlo;out[23]=xhi;out[24]=ratio;
 return 0;
}
