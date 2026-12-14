"""Exchange optimization for clock transport. Pure discovery, no proof claims."""
from extend import *
from scipy.optimize import linprog
from scipy.special import comb
class Search(Tile):
    def __init__(self,j,degree=2,m=4):
        super().__init__(j)
        self.d=degree+1
        self.L=3*self.d+2+self.n
        self.TL=self.params[0]
        self.qh=self.q0+np.arange(2*self.n+1)*(.5/self.span)
        self.qh[-1]=1.
        t=self.qh
        self.coeff=self.forms(t)
        self.tab=self.mesh(t,m,m,m)
        self.fp=(np.arange(17)/16)[:,None]
        self.entry=self.boundary()
        self.end=self.exitrows()
        self.gather=[set() for _ in range(4)]
        self.last=1.
    def forms(self,q):
        # q rows, local Bernstein polynomial tilts and derivative
        xi=(q-self.q0)/(1-self.q0)
        deg=self.d-1
        def B(d):return np.array([comb(d,k)*xi**k*(1-xi)**(d-k) for k in range(d+1)]).T
        O=np.zeros((len(q),1))
        y=B(deg-1)
        db=(np.hstack([O,y])-np.hstack([y,O]))*deg/(1-self.q0)
        start=self.start;N=self.n
        z=q*self.span-start
        i=np.minimum(z.astype(int),N-1)
        p=z-i
        s=np.eye(N+1)
        dp=np.zeros_like(s);dp[1:]=np.cumsum((s[1:]+s[:-1])*.5/self.span,axis=0)
        sp=(1-p[:,None])*s[i]+p[:,None]*s[i+1]
        delta=dp[i]+p[:,None]*.5/self.span*(sp+s[i])
        mat=np.zeros((8,len(q),self.L))
        for j in range(3):
            mat[j,:,j*self.d:(j+1)*self.d]=B(deg)
            mat[j+4,:,j*self.d:(j+1)*self.d]=db
        mat[3,:,3*self.d]=1
        mat[3,:,3*self.d+1:]=delta
        mat[7,:,3*self.d+1:]=sp
        return mat
    def boundary(self):
        parts=[]
        for l in self.fp[:,0]:
            q=(self.start+l)/self.span
            e,r,u=self.inlet0(q)
            e,r,u=map(np.ravel,np.broadcast_arrays(e,r,u))
            # Compare the first/last node at each inlet plane, with midpoint control.
            parts.append(np.stack([e,r,u,np.full_like(e,l)],axis=1))
        e,r,u,l=np.concatenate(parts).T
        return e,r,u,l
    def exitrows(self):
        y=np.linspace(0,1-self.q0,121)
        l=self.fp
        f,g=self.field(0,y,0,1.)
        s=lower((self.j+1-l[:,0])/400)[:,None]
        return tuple(v.ravel() for v in np.broadcast_arrays(f-s*s/C0,2*s/C0,y,l))
    def guess(self):
        self.construct(.00030,.00016)
        arr=[]
        for i in [0,1]:
            x=self.tilt(i,np.linspace(self.q0,1,self.d))
            arr.append(np.r_[np.concatenate(x),self.knots[i,0,0],self.knots[i,1]])
        return np.r_[np.concatenate(arr),.8]
    def check_b(self,u,add):
        e,r,w,l=self.entry
        z=self.forms((self.start+self.fp[:,0])/self.span)
        def A(i):
            k,_,m,g,*_=z@u[i*self.L:(i+1)*self.L]
            return g[idx]-r*k[idx]-w*m[idx]
        idx=(l*16).astype(int)
        score=-e+(1-l)*A(0)+l*A(1)+self.res
        # Always include the most binding samples throughout the interval.
        j=np.r_[tuple(np.argmax(np.where(idx==i,score,-1e30)) for i in range(17))]
        add.update(j.tolist())
        ids=np.asarray(sorted(add))
        sub=idx[ids]
        v=z[3,sub]-z[0,sub]*r[ids,None]-z[2,sub]*w[ids,None]
        M=np.hstack([(1-l[ids,None])*v,l[ids,None]*v,np.zeros((len(ids),1))])
        return score.max(),M,e[ids]-self.res
    def check_t(self,u,add):
        E,G,y,l=self.end
        zs=self.coeff[:,-1]
        def term(i):
            _,h,_,c,*_=zs@u[i*self.L:(i+1)*self.L]
            return y*h-c
        val=E+(1-l)*term(0)+l*term(1)
        score=val/G
        ids=np.arange(len(score)).reshape(17,-1)
        add.update(ids[np.arange(17),np.argmax(score.reshape(17,-1),axis=1)].tolist())
        k=np.asarray(sorted(add))
        v=y[k,None]*zs[1]-zs[3]
        M=np.hstack([(1-l[k,None])*v,l[k,None]*v,-G[k,None]])
        return score.max(),M,-E[k]
    def flow(self,u,bill=True):
        T,L,M,S,*_=self.params
        q,r,y,uu,A,x,p,Y,d,N2,N,inv,sm=self.tab
        fk=self.coeff
        h=T/M*fk[1]-T*T/L*(1-q)*fk[0]
        z=[]
        for i in [0,1]:
            w=u[i*self.L:(i+1)*self.L]
            k,l,m,g,dk,dl,dm,dg=[v[:,None] for v in fk@w]
            C=k*r+l*y+m*uu-g;dh=(h@w)[:,None]
            Cq=dk*r+dl*y+dm*uu-dg
            D=d+dh
            V=4*T*T*C+dh*(x*(d+D)-4*T*p)
            U=np.sqrt(N2+V)
            score=-Cq-D*C-dh*A+sm*m+inv*V/(U+N)-.001*T*np.sqrt(Y)
            du=-D+inv*(2*T*T/U)
            dv=-(A+C)+inv*(x*D-2*T*p)/U
            z.append((C,dh,score,du,dv))
        diff=z[1][0]-z[0][0];dh=z[1][1]-z[0][1]
        vt=Y+np.minimum(z[0][0],z[1][0])-p*p/x
        cost=self.b*T/(4*vt**1.5)
        pay=np.maximum(0,(diff*dh+cost*diff**2)*.25)
        slope=.25*(dh+2*cost*diff)*(pay>0)
        angle=.25*diff*(pay>0)
        errs=[]
        for i,(C,D,score,du,dv) in enumerate(z):
            err=score+pay+self.safety
            # At every clock time keep the worst violating state.
            active=self.gather[i+2]
            active.update((row*err.shape[1]+int(col)) for row,col in enumerate(np.argmax(err,axis=1)))
            ids=np.array(sorted(active))
            a,j=np.unravel_index(ids,err.shape)
            R=r[a,j,None];U=uu[a,j,None];P=y[a,j,None]
            Cg=fk[0,a]*R+fk[1,a]*P+fk[2,a]*U-fk[3,a]
            Cp=fk[4,a]*R+fk[5,a]*P+fk[6,a]*U-fk[7,a]
            H=h[a]
            V=du[a,j,None]*Cg+dv[a,j,None]*H+sm[a,j,None]*fk[2,a]-Cp
            A0=slope[a,j,None]*Cg+angle[a,j,None]*H
            mat=np.hstack([-A0,A0,np.zeros((len(ids),1))])
            mat[:,i*self.L:(i+1)*self.L]+=V
            errs.append((err.max(),mat,mat@u-err[a,j]))
        return errs
    def fit(self,safety=.00014,res=.00006,verbose=False):
        self.safety=safety;self.res=res
        u=self.guess()
        t=np.r_[np.tile(np.r_[np.repeat([.035,.006,.003],self.d),.025,np.full(self.n+1,.04)],2),2.]
        obj=np.zeros_like(t);obj[-1]=1
        # Admissible trust box. Only candidates passed to C++ can be used as evidence.
        lim=np.r_[np.repeat([.42,.09,.04],self.d),.8,np.full(self.n+1,.5)]
        low=-np.r_[lim,lim,.1];high=np.r_[lim,lim,4.]
        best=None
        for j in range(24):
            b=self.check_b(u,self.gather[0]);f=self.check_t(u,self.gather[1])
            rows=[b,f,*self.flow(u)]
            err=max(v[0] for k,v in enumerate(rows) if k!=1)
            if verbose:print('step',j,'max',*(round(v[0]*1e6,2) for v in rows),'epigraph',u[-1],'cuts',sum(map(len,self.gather)),flush=True)
            if err<=1e-6 and (best is None or f[0]<best[0]):best=(f[0],u.copy(),j)
            if j>1 and err<=3e-7 and f[0]-u[-1]<=1e-5:break
            M=np.vstack([r[1] for r in rows])
            v=np.concatenate([r[2] for r in rows])
            rad=1 if j<6 else .5 if j<9 else .2 if j<12 else .03
            limits=list(zip(np.maximum(u-t*rad,low),np.minimum(u+t*rad,high)))
            limits[-1]=(-.1,4.)
            out=linprog(obj,A_ub=M,b_ub=v,bounds=limits,method='highs-ds',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
            if not out.success:raise RuntimeError(out.message)
            u=out.x
        return best
    def numbers(self,u):
        return np.array([np.r_[x[:self.d*3],(self.coeff[3,::2]@x),(self.coeff[7,::2]@x)[:-1]] for x in u[:-1].reshape(2,-1)])
if __name__=='__main__':
    for j in map(int,sys.argv[1:]):
        z=Search(j,degree=int(os.environ.get('DEG',2)))
        res=z.fit(verbose=os.environ.get('DEBUG'))
        if res:
            v,w,it=res
            print('DONE',j,v,it,flush=True)
            np.savetxt('tmp/%02d.pol'%j,z.numbers(w))
        else:print('FAIL',j,flush=True)
