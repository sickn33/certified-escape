from estimate import *
from scipy.optimize import minimize_scalar
class Shift(Flight):
    def inlet0(self,a):
        rm,ym,um=self.domain(a)
        _,l,h,c,x,y=self.inlet.T
        ok=l<=rm
        r=(l[:,None]+(np.minimum(rm,h)-l)[:,None]*np.linspace(0,1,7))[ok]
        u=np.linspace(0,um,8)
        W,G=self.field(r[:,:,None],0,u,a)
        d=W-(c[ok,None,None]+x[ok,None,None]*r[:,:,None]+y[ok,None,None]*u)
        return d,r[:,:,None],u
    def full(self,a,m=10,k=6,N=72):
        T,L,M,S,E,K,D,H=self.params
        self.a=a;self.N=N
        self.e,self.r0,self.um=self.inlet0(a)
        self.t0=self.field(0,np.linspace(0,1-a,601),0,1.)[0]
        self.h=h=(1-a)/N
        q=a+(np.arange(N)+.5)*h
        x1,l,v=np.meshgrid(np.linspace(0,1,m+1),np.linspace(0,1,m+1),np.linspace(0,1,k+1),indexing='ij')
        q=q[:,None]
        rm,ym,um=self.domain(q)
        r=x1.ravel()*rm;y=l.ravel()*(q-a);u=v.ravel()*um
        W,G=self.field(r,y,u,q)
        s=S*u;p=M*y
        x2=1-2*L*r-2*T*(1-q)*p;x=np.sqrt(x2)
        A=W+1/x;Y=W+2/x
        d0=T*G[:,:,1]/M-T*T/L*(1-q)*G[:,:,0]
        inv=self.b*(1-s)/(1-.95*s)
        sm=self.b*(1-s)**2*(20*T/self.c/S)
        pr=G[:,:,3]-sm*G[:,:,2]
        self.array=(q,r,y,u,A,x2,p,Y,d0,pr,inv,sm)
    def cost(self,k,l=0,m=0,kp=0,lp=0,mp=0,info=False):
        a=self.a;T,L,M,S,E,K,D,H=self.params;h=self.h
        value=self.e+k*self.r0+m*self.um
        cur=value.min()
        q,r,y,u,A,x2,p,Y,d0,pr,inv,sm=self.array
        j=k+kp*(q-a);j2=l+lp*(q-a);j3=m+mp*(q-a)
        if info:print('init',cur,np.unravel_index(value.argmin(),value.shape))
        slope=T/M*j2-T*T/L*(1-q)*j
        d=d0+slope
        e=j*r+j2*y+j3*u
        base=4*T*T*(Y+e)-4*T*p*d+x2*d*d
        rest=pr+d*(A+e)-sm*j3+kp*r+lp*y+mp*u
        rest=rest-pr-d0*A+inv*np.sqrt(4*T*T*Y-4*T*p*d0+x2*d0*d0)+.001*T*np.sqrt(Y)
        for t in range(self.N):
            def f(z):return rest[t]-d[t]*z-inv[t]*np.sqrt(base[t]-4*T*T*z)
            mid=cur+h/2*f(cur).min()
            rate=f(mid)
            if info and t%16==0:print(t,cur,rate.min(),rate.max(),np.unravel_index(rate.argmin(),(11,11,7)))
            cur+=h*rate.min()
        return np.sqrt(C0*(self.t0-cur+(l+lp*(1-a))*np.linspace(0,1-a,601)).max())
if __name__=='__main__':
    for id,dt in [('08',.05),('08',.06),('08',.07),('10',.08),('10',.09),('12',.10),('12',.11)]:
        obj=Shift(id);a=1-dt/obj.T;obj.full(a)
        f=obj.cost(0)
        opt=minimize_scalar(obj.cost,method='bounded',bounds=(-.05,.08))
        print(id,dt,f,opt.x,opt.fun,flush=True)
