from design import *
from launch import J
# First breakpoint blocks on a mesh scaled by 400. The final block is a cap.
parts=[(0,4),(4,6),(6,7),(7,9),(9,12),(12,24)]
B0=len(parts)+1
def solve(which,steps=(400,200,100),delta=1.,step=1,extra=.0000022,save=False,offset=1.):
    ticks=[np.arange(int(round(q*s))+1)/s for q,s in zip([.06,.1,.23],steps)]
    A,B,G=ticks
    n,m,g=map(len,ticks)
    i,j,k=B0+n,B0+n+m,B0+n+m+g
    mass=np.r_[np.zeros(B0),A,B,G,.06,.10,.23]
    N=len(mass)
    amp=np.full(N,.000998 if which=='strict' else 0.)

    loss=np.r_[np.full(B0,2.4e-6),*[np.full(len(x),1/(4*h*h)+4.e-6) for x,h in zip(ticks,steps)],[2.4e-6]*3]*delta
    src=json.loads(gzip.decompress(Path('openings.json.gz').read_bytes()))
    y=np.zeros(N)
    out=[]
    low=.00017*delta
    def lag(U,V,k):
        gap=np.r_[V,k][None,:]-U[:,None]
        return np.where(gap>1.e-10,gap,np.inf)
    D1=lag(A,B,.1);D2=lag(B,G,.23)
    def price(Y):
        q0=[min(0.,((Y[B0+max(1,l):B0+r+1]-Y[h])/A[max(1,l):r+1]).min())-low for h,(l,r) in enumerate(parts)]
        q0.append(min(0.,(Y[k]-Y[B0-1])/.06)-low)
        q1=np.minimum(0,((np.r_[Y[i:j],Y[k+1]][None,:]-Y[B0:i,None])/D1).min(axis=1))-low
        q2=np.minimum(0,((np.r_[Y[j:k],Y[k+2]][None,:]-Y[i:j,None])/D2).min(axis=1))-low
        return np.r_[q0,np.minimum(q1[1:],q1[:-1]),np.minimum(q2[1:],q2[:-1])]
    def avg(U):return np.r_[U[0],np.minimum(U[1:],U[:-1]),U[-1]]
    def pay(q):return np.r_[q[:B0],avg(q[B0:i-1]),avg(q[i-1:])]
    diags=np.array([1.e6]*3)
    for h,(left,right) in enumerate(zip(J,J[1:])):
        times=time[np.unique(np.r_[np.arange(left,right,step),right])]
        r=fieldmass(src['late'+str(h)],g,.000025*offset)
        y[j:k]=r**2*v[left]**2-2/x[left]
        for col,h0 in enumerate(('06','10','23')):
            masspp,curves=src['real%s_%d'%(h0,h)]
            mass[k+col]=masspp/1.e6
            r=fieldmass(curves,1,.0000002)[0]
            y[k+col]=r**2*v[left]**2-2/x[left]
        incoming=y[:B0].copy()
        faces=[]
        def renew(z,nodes,queries,sl):
            r=fieldmass(src[which+str(h)],nodes,z)[:len(queries)]
            init=r*r*v[left]**2-2/x[left]
            if h:
                prev=y[sl]
                new=(init[1:]+init[:-1])>(prev[1:]+prev[:-1])
                y[sl]=np.minimum(np.where(np.r_[new[0],new],init,prev),np.where(np.r_[new,new[-1]],init,prev))
            else:
                y[sl]=init
                new=np.ones(len(init)-1,bool)
            faces.append(new.astype(int).tolist())
        renew(extra/2,1+steps[0]//10,A,slice(B0,i))
        renew(extra,m,B,slice(i,j))
        side=np.interp(A,B,y[i:j])-0.000002
        y[B0:i]=np.minimum(y[B0:i],side)
        
        if save and h:
            prev0=np.array([r[2] for r in out[-1][1][-1][1]])*1.e-15
            for b0,sl in zip(faces,[slice(B0,i),slice(i,j)]):
                values=np.array(b0)==0
                allowed=np.r_[values,False]|np.r_[False,values]
                y[sl]=np.where(allowed,np.minimum(y[sl],prev0[sl]*v[left]**2-2/x[left]-1.e-10),y[sl])
            y[B0:i]=np.minimum(y[B0:i],np.interp(A,B,y[i:j])-0.000002)
            
        # The dry arc may also restart on the current launch bound, or continue if higher.
        current=fieldmass(src[which+str(h)],m,1.e-8)[0]**2*v[left]**2-2/x[left]
        if h:y[:B0]=np.maximum(incoming-1.e-10,current)
        else:y[:B0]=current
        y[0]=min(y[0],y[B0]-1.e-6)
        speed=b/(1+mass)*(1-loss)
        def rhs(row,Y,qq):
            r1,r2,r3,r4,_,_=row
            cyc=Y+r4
            cross=r3+r2*cyc
            ss=2*np.sqrt((speed+cross)*(speed-cross))+amp
            assert np.isfinite(ss).all()
            ss[:j]+=qq*b/c/np.sqrt(cyc[:j])
            return ss*r1
        H=geometry(times);half=geometry((times[:-1]+times[1:])/2)
        def scalars(row,Y,rate):
            r1,_,_,r4,gravity,v2p=row
            R=(Y+r4)/r1**2
            D=(rate-gravity-R*v2p)/r1**2
            return np.stack([R,D],1)
        stage=[]
        for t,dt in enumerate(np.diff(times)):
            qa=price(y)
            def run(q):
                c=pay(q)
                r1=rhs(H[t],y,c)
                r2=rhs(half[t],y+.5*dt*r1,c)
                r3=rhs(half[t],y+.5*dt*r2,c)
                r4=rhs(H[t+1],y+dt*r3,c)
                yn=y+dt/6*(r1+2*r2+2*r3+r4)
                return yn,r1,rhs(H[t+1],yn,c)
            q=np.minimum(qa,price(run(qa)[0]))
            for ii in range(2 if save else 0):
                yn,ra,rb=run(q)
                q=np.minimum(q,price(yn))
            yn,ra,rb=run(q)
            if save:
                coeff=np.column_stack([scalars(H[t],y,ra),scalars(H[t+1],yn,rb)])
                tri=np.rint(coeff*1.e15).astype('int64').tolist()
                if stage:
                    assert all(abs(r[0]-s[2])<10 for r,s in zip(tri,stage[-1][1]))
                    for r,s in zip(tri,stage[-1][1]):r[0]=s[2]
                stage.append([np.floor(q*1.e9).astype('int64').tolist(),tri])
            y=yn
            diags=np.minimum(diags,[y[B0]-y[0],(np.interp(A,B,y[i:j])-y[B0:i]).min(),(np.interp(B,G,y[j:k])-y[i:j]).min()])
        out.append([faces,stage])
    print(which,steps,delta,step,offset,np.round(V*np.sqrt(y[:B0]),9),diags,flush=True)
    return out
if __name__=='__main__':
    for w0 in ('weak','strict'):
        r=solve(w0,save=True)
        Path('three-'+w0+'.json.gz').write_bytes(gzip.compress(json.dumps(r,separators=(',',':')).encode(),mtime=0))
