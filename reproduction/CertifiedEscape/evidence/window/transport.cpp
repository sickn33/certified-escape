// A transport proof for a continuum of last-leg durations. The base inequalities
// on the enclosing clock domain are checked separately with the identical P graph.
#include "net.hpp"
#include <string>
int J,span,start;
I A0,hi,precision;
int Deg;
struct Tilt{
    I weight[4]{};
    // Convert the input Bernstein controls to power coefficients once.
    void power(){
        if(Deg==1)weight[1]=weight[1]-weight[0];
        if(Deg==2){
            weight[2]=weight[2]-2*weight[1]+weight[0];
            weight[1]=2*(weight[1]-weight[0]);
        }
        if(Deg==3){
            weight[3]=weight[3]-3*weight[2]+3*weight[1]-weight[0];
            weight[2]=3*(weight[2]-2*weight[1]+weight[0]);
            weight[1]=3*(weight[1]-weight[0]);
        }
    }
    D value(D t,bool slope=false) const {
        D z=0;
        for(int i=Deg;i>=int(slope);--i)
            z=t*z+D(slope?I(i)*weight[i]*span/(J+1):weight[i]);
        return z;
    }
};
struct Shift{
    Tilt k,l,m;
    vector<I> z,s,h;
};
Shift sh[2];
struct Plane{I range,base,dr,du;};
vector<Plane> planes;
long long tested=0,budget=10000000;
double worst=-1e30;
V region(const V& a) {
    I q=a[3];
    auto R=[](I q){return sq(1-q)*(1+DX*q);};
    auto U=[](I q){return (1-q)*(1+HH*q);};
    I len=q-A0;
    len.l=max(0.,len.l);len.h=max(0.,len.h);
    return {a[0]*I(R(q.h).l,R(q.l).h),a[1]*len,a[2]*I(U(q.h).l,U(q.l).h),q};
}
D var(const V& a,int j){D x(a[j]);x.g[j]=1;return x;}
struct Add{D val,dir,mass,clock;};
// At an exact clock knot the right and left polynomial values agree by
// construction. Both one-sided derivatives are tested on closed intervals.
Add graph(const V& a,int index,int t) {
    const auto& d=sh[index];
    D r=var(a,0),y=var(a,1),u=var(a,2),q=var(a,3);
    D Q=(span*q-start)/(J+1);
    D k=d.k.value(Q),l=d.l.value(Q),m=d.m.value(Q);
    D kp=d.k.value(Q,true),lp=d.l.value(Q,true),mp=d.m.value(Q,true);
    D h=D(T/M0)*l-D(sq(T)/L)*(1-q)*k;
    D z=span*q-(start+t);
    D amount=D(d.z[t])+z*(D(d.s[t]/span)+z*D(d.h[t]));
    D rate=D(d.s[t])+2*span*z*D(d.h[t]);
    return {k*r+l*y+m*u-amount,h,m,kp*r+lp*y+mp*u-rate};
}
struct Diff{D rho[2];I cost;bool valid=false;};
Diff contact(const V& a,const Net& n,int t) {
    Diff out;
    D r=var(a,0),y=var(a,1),u=var(a,2),q=var(a,3);
    D P=D(M0)*y,s=D(S0)*u;
    D x2=1-2*D(L)*r-2*D(T)*(1-q)*P;
    D F(n.v);F.g=n.g;
    if(x2.v.l<=0)return out;
    D X=rt(x2),A=F+1/X,Y=F+2/X;
    D gr(n.g[0]),gy(n.g[1]);gr.g=n.h[0];gy.g=n.h[1];
    D d=D(T/M0)*gy-D(sq(T)/L)*(1-q)*gr;
    D B=D(b)*(1-s)/(1-D(I(19)/20)*s);
    D M=D(20*T*b/(c*S0))*sq(1-s);
    D N2=D(4*sq(T))*Y-4*D(T)*P*d+x2*sq(d);
    if(Y.v.l<=0||N2.v.l<=0||B.v.l<=0)return out;
    D N=rt(N2);
    Add tilt[2];
    double vmin=1e30;
    for(int i=0;i<2;i++){
        auto g=graph(a,i,t);tilt[i]=g;
        I V=Y.v+g.val.v-sq(P.v)/x2.v;
        if((F.v+g.val.v).l<=0||V.l<=0)return out;
        vmin=min(vmin,V.l);
        D V2=D(4*sq(T))*g.val+g.dir*(x2*(2*d+g.dir)-4*D(T)*P);
        D modified=N2+V2;
        if(modified.v.l<=0)return out;
        // Exact residual difference. Do not subtract two large interval norms.
        out.rho[i]=D(0)-g.clock-(d+g.dir)*g.val-g.dir*A+
            B*V2/(N+rt(modified))+M*g.mass-D(margin*T)*rt(Y);
    }
    // The full-thrust comparison implies coast throughout the interpolation.
    I mu=n.g[2]+I(min(tilt[0].mass.v.l,tilt[1].mass.v.l),max(tilt[0].mass.v.h,tilt[1].mass.v.h));
    if((B.v*2*T*rt(I(vmin))+M.v*mu).l<=0)return out;
    // Differences of the linear shifts with shared state dependence.
    auto delta=[&](const Tilt& x,const Tilt& y){
        I Q=(span*a[3]-start)/(J+1);
        I v=0;
        for(int i=Deg;i>=0;--i)v=v*Q+(y.weight[i]-x.weight[i]);
        return v;
    };
    I dk=delta(sh[0].k,sh[1].k),dl=delta(sh[0].l,sh[1].l),dm=delta(sh[0].m,sh[1].m);
    I z=span*a[3]-(start+t);
    I dz=sh[1].z[t]-sh[0].z[t]+z*((sh[1].s[t]-sh[0].s[t])/span+z*(sh[1].h[t]-sh[0].h[t]));
    I dv=dk*a[0]+dl*a[1]+dm*a[2]-dz;
    I dh=(T/M0)*dl-(sq(T)/L)*(1-a[3])*dk;
    I bill=dv*dh+b*T*sq(dv)/(4*I(vmin)*rt(I(vmin)));
    out.cost=I(0,max(0.,(bill/4).h));
    out.valid=true;
    return out;
}
D inlet(const V& a,const Net& n,const Plane& p) {
    D f(n.v);f.g=n.g;
    D g=graph(a,0,0).val,h=graph(a,1,0).val;
    D price=D(p.base)+var(a,0)*D(p.dr)+var(a,2)*D(p.du);
    return price-f-g-(span*var(a,3)-start)*(h-g);
}
D terminal(const V& a,const Net& n,bool cut){
    // a[0] is the duration interpolation parameter, y=a[1].
    D l=var(a,0),time=(J+1-l)/400;
    D z=(J+1-20-l)/28;
    D speed=(816960+z*(215815+z*(-11308+2258*z)))/1000+D(precision);
    const I R=I(6578137)/1000*(140+I(56362666731277.)/100000000000000.);
    D threshold=sq(speed)*D(R/I(398600440000.));
    if(cut)return 1+4*time*D(K+2*T)-threshold;
    D f(n.v);f.g[1]=n.g[1];
    auto val=[&](int i){
        const auto& g=sh[i];
        return var(a,1)*g.l.value(1)-D(g.z.back());
    };
    return f+val(0)+l*(val(1)-val(0))-threshold;
}
void describe(const char *msg,const V& a,I score){
 cout<<msg;for(auto u:a)cout<<' '<<u.l<<' '<<u.h;
 cout<<" rate "<<score.l<<' '<<score.h<<endl;
}
// kind=0,1,2,3 for contact, inlet, terminal energy and low-energy cutoff.
bool verify(Box root,int kind,int t){
 vector<Box> st={root};
 while(!st.empty()){
    Box box=st.back();st.pop_back();
    auto hat=box.a;
    if(++tested>budget||box.depth>76){describe("UNKNOWN",hat,I(0));return false;}
    if(kind==1){
        V Y=region({1,1,1,hat[3]});
        bool skip=false;
        for(int j:{0,2}){
            hat[j].h=min(hat[j].h,Y[j].h);
            skip|=hat[j].l>hat[j].h;
        }
        if(skip)continue;
        box.a=hat;
    }
    V a=kind?hat:region(hat),m=center(a),mh=center(hat);
    V axis=a,mid=m;
    if(kind>=2)axis[0]=mid[0]=0;
    Net F=network(axis,!kind),f=network(mid,false);
    F.v=meet(F.v,centered(f.v,F.g,axis,mid));
    double score[4]={},failed=-1;
    auto weights=[&](V g){
        for(int k=0;k<4;k++){
            double w=(hat[k].h-hat[k].l);
            double f=kind||k==3?1:k==0?1.12*(1-hat[3].l)*(1-hat[3].l):k==1?(hat[3].h-A0.l):1.12*(1-hat[3].l);
            double influence=absmax(g[k])*f;
            if(!kind&&k==3)influence+=2.5*hat[0].h*absmax(g[0])*(1-hat[3].l)+hat[1].h*absmax(g[1])+1.2*hat[2].h*absmax(g[2]);
            score[k]=max(score[k],influence*w);
        }
    };
    if(kind){
        auto eval=[&](const V& p,const Net& net){
            return kind==1?inlet(p,net,planes[t]):terminal(p,net,kind==3);
        };
        D E=eval(a,F),e=eval(m,f);
        I val=meet(E.v,centered(e.v,E.g,a,m));
        if(val.h<0){worst=max(worst,val.h);continue;}
        if(e.v.l>0&&(kind>1||m[0].h<=region({1,1,1,m[3]})[0].l)){
            describe("EDGE_FAILED",m,e.v);return false;
        }
        weights(E.g);
    }else{
        for(int j=0;j<4;j++) F.g[j]=meet(F.g[j],centered(f.g[j],F.h[j],a,m));
        Diff d=contact(a,F,t);
        if(!d.valid){
            for(int j=0;j<4;j++)score[j]=(hat[j].h-hat[j].l);
        }else{
            Diff p=contact(m,f,t);
            if(!p.valid)abort();
            double sup=-1e30;
            for(int i=0;i<2;i++){
                D rho=d.rho[i];
                I val=meet(rho.v,centered(p.rho[i].v,rho.g,a,m))+d.cost;
                sup=max(sup,val.h);
                if(val.h>=0){
                    weights(rho.g);
                    if(p.rho[i].v.l>0){describe("SHIFT_FAILED",m,p.rho[i].v);return false;}
                }
            }
            if(sup<0){worst=max(worst,sup);continue;}
        }
    }
    int k0=-1;
    for(int k=0;k<4;k++){
       if(!(hat[k].l<mh[k].l&&mh[k].l<hat[k].h))continue;
       double q=(box.depth%12==11)?(hat[k].h-hat[k].l):score[k];
       if(q>failed){k0=k;failed=q;}
    }
    if(k0<0){describe("INDISTINCT",a,I(0));return false;}
    Box l=box,h=box;l.depth++;h.depth++;
    l.a[k0].h=h.a[k0].l=mh[k0].l;
    st.push_back(h);st.push_back(l);
 }
 return true;
}
I between(int i){
    I a=I(start+i)/span,b=I(start+i+1)/span;
    return {max(0.,a.l),min(1.,b.h)};
}
int main(int argc,char**argv){
 if(argc<6)return 2;
 cout<<setprecision(17);
 ifstream input(argv[1]);
 for(double& v:w)if(!(input>>v)||!isfinite(v)||abs(v)>100)return 2;
 string extra;if(input>>extra)return 2;
 J=stoi(argv[3]);
 if(J<20||J>=48)return 2;
 span=J<32?32:J<40?40:48;
 start=span-J-1;A0=I(start)/span;
 ifstream cuts(argv[2]);
 if(!(cuts>>Deg)||Deg<1||Deg>3)return 2;
 for(int i=0;i<2;i++){
    auto& d=sh[i];
    auto read=[&](I& x){
        double v;if(!(cuts>>v)||!isfinite(v)||abs(v)>2)exit(2);
        x=v;
    };
    for(Tilt *t:{&d.k,&d.l,&d.m}){
        for(int j=0;j<=Deg;++j)read(t->weight[j]);
        t->power();
    }
    d.z.resize(J+2);d.s.resize(J+1);d.h.resize(J+1);
    for(auto& z:d.z)read(z);
    for(auto& z:d.s)read(z);
    for(int j=0;j<=J;j++)d.h[j]=d.z[j+1]-d.z[j]-d.s[j]/span;
 }
 if(cuts>>extra)return 2;
 int headroom=stoi(argv[4]);
 if(headroom<=0||headroom>=1000)return 2;
 precision=I(headroom)/1000;
 for(I* k:{&b,&c,&T,&L,&M0,&S0,&E0,&K,&DX,&HH}){
   if(!(cin>>k->l>>k->h)||!isfinite(k->h)||!(k->h>=k->l&&k->l>0))return 2;
 }
 if(!(DX.h<1&&HH.h<1&&S0.h<1&&T.h<.2))return 2;
 int rows;if(!(cin>>rows)||rows!=256)return 2;
 for(int k=0;k<rows;k++){
   int type;double lo,hi,bound,dr,du;
   if(!(cin>>type>>lo>>hi>>bound>>dr>>du)||!isfinite(bound)||!isfinite(dr)||!isfinite(du)||!(lo<=hi)||type!=0)return 2;
   planes.push_back({I(lo,hi),bound,dr,du});
 }
 if(cin>>extra)return 2;
 string cmd=argv[5];
 if(cmd=="edges"&&argc==6){
    for(int k=0;k<rows;k++)
      if(!verify({{planes[k].range,I(0),I(0,1),between(0)}},1,k))return 3;
    cout<<"ENTRANCE "<<J<<" "<<tested<<" "<<worst<<endl;
    tested=0;worst=-1e30;
    if(!verify({{I(0,1),I(0,(1-A0).h),0,1}},2,0))return 3;
    if(!verify({{I(0,1),0,0,1}},3,0))return 3;
    cout<<"EXIT "<<J<<" "<<tested<<" "<<worst<<endl;
    return 0;
 }
 if(cmd!="hjb"||argc!=8)return 2;
 int left=stoi(argv[6]),right=stoi(argv[7]);
 if(left<0||left>=right||right>J+1)return 2;
 if(getenv("NODE_CAP"))budget=stoll(getenv("NODE_CAP"));
 for(int k=left;k<right;k++){
    Box root{{I(0,1),I(0,1),I(0,1),between(k)}};
    if(!verify(root,0,k))return 3;
 }
 cout<<"EXTEND "<<J<<" "<<left<<" "<<right<<" "<<tested<<" "<<worst<<endl;
 return 0;
}
