#include <cmath>
#include <limits>
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <iomanip>
using namespace std;
struct I {
    double l,h;
    I(double a=0):l(a),h(a){}
    I(double a,double b):l(a),h(b){}
};
#include "outward.h"
int main(int argc,char**argv){
    if(argc>1){
        switch(argv[1][0]){
            case 'r': rt(I(-1.,1.));break;
            case 'd': I(1.)/I(0.,2.);break;
            case 'o': above(numeric_limits<double>::max());break;
            case 'm': fesetround(FE_DOWNWARD);if(!environment_ok())return 2;break;
        }
        return 0;
    }
    if(!environment_ok())return 3;
    cout<<hexfloat;
    char c;double x,y,z,t;
    auto get=[](){
        uint64_t n;double a;
        if(!(cin>>n))exit(4);
        memcpy(&a,&n,8);return a;
    };
    while(cin>>c){
        auto put=[](I u){cout<<u.l<<' '<<u.h<<' ';};
        if(c=='a'){
            x=get();y=get();z=get();t=get();
            I a(x,y),b(z,t);
            put(a+b);put(a-b);put(a*b);put(sq(a));
            if(z>0.)put(a/b);
        }else if(c=='r'){
            x=get();
            put(rt(I(x)));
        }else if(c=='t'){
            x=get();
            put(th(I(x)));
        }else return 5;
        cout<<'\n';
    }
    return cin.eof()?0:6;
}
