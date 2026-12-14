"""Clock continuation search. Its output has to pass the C++ MPFR checker."""
from shift import *
from lower import speed
def lower(t):return np.array([float(speed(x)) for x in t])
class Tile(Shift):
    def __init__(self,j):
        self.j=j
        self.span=32 if j<32 else 40 if j<40 else 48
        super().__init__('%02d'%(self.span//4))
        self.start=self.span-j-1
        self.q0=self.start/self.span
        self.a=self.q0+np.arange(2)/self.span
        self.n=j+1
        self.q=self.q0+np.arange(self.n+1)/self.span
        self.q[-1]=1.
        t=np.loadtxt('results/approx.txt')
        X=t[(t[:,0]==self.span/4)&(t[:,1]>=j)&(t[:,1]<=j+1),2:]
        self.v=X[::-1].copy()
    def mesh(self,tt,m=6,yd=6,ud=5):
        T,L,M,S,E,K,D,H=self.params
        q=tt[:,None]
        rm,ym,um=self.domain(q)
        A,Y,U=np.meshgrid(np.linspace(0,1,m+1),np.linspace(0,1,yd+1),np.linspace(0,1,ud+1),indexing='ij')
        r=A.ravel()*rm;y=Y.ravel()*(q-self.q0);u=U.ravel()*um
        W,G=self.field(r,y,u,q)
        d=T/M*G[:,:,1]-T*T/L*(1-q)*G[:,:,0]
        s=S*u;p=M*y
        x2=1-2*L*r-2*T*(1-q)*p;x=np.sqrt(x2)
        Y=W+2/x
        N2=4*T*T*Y-4*T*p*d+x2*d*d
        inv=self.b*(1-s)/(1-.95*s)
        sm=self.b*(1-s)**2*(20*T/self.c/S)
        return q,r,y,u,W+1/x,x2,p,Y,d,N2,np.sqrt(N2),inv,sm
    def tilt(self,i,q):
        z=self.v[i]
        return [v+y*(q-self.a[i]) for v,y in zip(z,z[3:])]
    def matrix(self,tab,i):
        T,L,M,S,*_=self.params
        q,r,y,u,A,x,p,Y,d,N2,N,inv,sm=tab
        k,l,m=self.tilt(i,q);kp,lp,mp=self.v[i,3:]
        h=T*l/M-T*T/L*(1-q)*k
        g=k*r+l*y+m*u
        rest=kp*r+lp*y+mp*u+(d+h)*g+h*A-sm*m+.001*T*np.sqrt(Y)
        norm=4*T*T*g+h*(x*(2*d+h)-4*T*p)
        def val(delta):
            V=norm-4*T*T*delta
            return rest-(d+h)*delta-inv*V/(np.sqrt(N2+V)+N)
        def f(i,delta):
            V=norm[i]-4*T*T*delta
            return (rest[i]-(d[i]+h[i])*delta-inv[i]*V/(np.sqrt(N2[i]+V)+N[i])).min()
        return g,h,val,f
    def construct(self,cushion=.00052,reserve=.00012):
        tt=self.q;N=self.n;h=1/self.span
        tab=self.mesh(tt)
        vals=np.zeros((2,2,N+1))
        for i,a in enumerate(self.a):
            e,r,u=self.inlet0(a)
            k,l,m=self.tilt(i,a)
            start=(e+r*k+u*m).min()-reserve
            g,hh,val,f=self.matrix(tab,i)
            v,s=vals[i]
            v[i]=start
            def prop(r,t):
                s[r]=f(r,v[r])-cushion
                v[t]=v[r]+s[r]*h*(t-r)
                for _ in range(3):
                    s[t]=f(t,v[t])-cushion
                    v[t]=v[r]+.5*(s[r]+s[t])*h*(t-r)
            if i==1:prop(1,0)
            for x in range(i,N):prop(x,x+1)
        self.knots=vals
    def check(self):
        n=6
        tt=np.linspace(self.q0,1,n*self.n+1)
        d=tt*self.span-self.start
        ix=np.clip(d.astype(int),0,self.n-1)
        z=d-ix
        tab=self.mesh(tt)
        T,L,M,S,*_=self.params
        q,r,y,u,A,x,p,Y=tab[:8]
        Fx=[];Hx=[];W=[];J=[]
        for i in [0,1]:
            g,h,val,_=self.matrix(tab,i)
            v,s=self.knots[i]
            d0=v[ix];d1=v[ix+1];ds=s[ix]/self.span
            dd=d1-d0-ds
            delta=d0+z*(ds+z*dd)
            dp=(ds+2*z*dd)*self.span
            W.append(g-delta[:,None])
            Hx.append(h)
            Fx.append(val(delta[:,None])-dp[:,None])
            J.append(delta)
        transverse=np.minimum(W[0],W[1])+Y-p*p/x
        assert transverse.min()>0
        diff=W[1]-W[0]
        pay=.25*(np.maximum(diff*(Hx[1]-Hx[0]),0)+self.b*T*diff**2/(4*transverse**1.5))
        slack=np.minimum(Fx[0],Fx[1])-pay
        def entrant(ii,z):
            a,A=self.a
            e,r,u=self.inlet0(a+(A-a)*z)
            gap=e
            for i,lamb in enumerate([1-z,z]):
                k,_,m=self.tilt(i,a+(A-a)*z)
                gap=gap+lamb*(k*r+m*u-J[i][ii])
            return gap.min()
        entr=min(entrant(i,z) for i,z in enumerate(np.linspace(0,1,n+1)))
        y=np.linspace(0,1-self.q0,301)
        W0=self.field(0,y,0,1)[0]
        l=np.linspace(0,1,101)[:,None]
        term=W0+(1-l)*(self.tilt(0,1)[1]*y-J[0][-1])+l*(self.tilt(1,1)[1]*y-J[1][-1])
        # y <= (j+1)/span on enlarged domain
        width=np.sqrt(C0*term.max(1))-lower((self.j+1-l[:,0])/400)
        return (pay.max(),slack.min(),entr,width.max(),width.argmax()/100)
    def export(self):
        return np.hstack([self.v,self.knots[:,0],self.knots[:,1,:-1]])
if __name__=='__main__':
    args=list(map(float,sys.argv[1:]))
    for j in range(20,48):
        X=Tile(j)
        X.construct(*args)
        r=X.check()
        print(j,'price/slack/inlet',*(round(v*1e6,1) for v in r[:3]),'width',round(r[3],6),r[4],flush=True)
        np.savetxt('tmp/%02d.ext'%j,X.export())
