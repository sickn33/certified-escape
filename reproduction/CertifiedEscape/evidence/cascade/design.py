"""Propose a lower function at each of the two allowed mass layers. No inequality relies on this solver."""
from arcinit import *
import gzip,sys,json
from pathlib import Path
from scipy.interpolate import BPoly,BarycentricInterpolator
J=(2842,2950,3120,3380,3700,4096)
X=BPoly.from_derivatives(time,np.array([x,p,f]).T);W=BPoly.from_derivatives(time,np.array([w,g]).T)
DX=X.derivative();DDX=DX.derivative();DW=W.derivative()
def geometry(t):
    x=X(t);w=W(t);p=DX(t);f=DDX(t);g=DW(t)
    v2=p*p+w*w
    return np.stack([np.sqrt(v2),(w*f-p*g-w*v2/x)/v2**1.5,w/(x*x*np.sqrt(v2)),2/x,2*p/x**2,2*(p*f+w*g)],1)
def fieldmass(family,count,headroom):
    t,r=np.array([row[:2] for row in family],float).T
    if count==1:return r-headroom
    h=np.linspace(0,1,len(t))
    v=np.linspace(0,1,count)
    def ev(z):
        return BarycentricInterpolator(h,z,rng=42)(v)
    return ev(t*r)/ev(t)-headroom
def make(which,safety=1.,low_guard=.00035):
    a=np.linspace(0,.1,21);g=np.linspace(0,.23,24)
    JH=np.r_[g,.23]
    d=JH[None,:]-a[:,None]
    d=np.where(d>1.e-10,d,np.inf)
    mass=np.r_[0,a,g,.1,.23];count=len(mass)
    i,j=22,46
    assert count==48
    amp=np.full(48,.000995 if which=='strict' else 0)
    amp[-2:]=0.
    loss=np.r_[5.e-6,np.full(len(a),.005**2/4+9.e-6),np.full(len(g),.01**2/4+9.e-6),[5.e-6,5.e-6]]*safety
    src=json.loads(gzip.decompress(Path('joins.json.gz').read_bytes()))
    y=np.zeros(48);r=fieldmass(src[which],len(a),.0000058)
    y[1:i]=r**2*v[J[0]]**2-2/x[J[0]]
    y[0]=y[1]-.000001
    out=[]
    for h,(left,right) in enumerate(zip(J,J[1:])):
        times=time[left:right+1]
        r=fieldmass(src['late'+str(h)],len(g),.000025)
        y[i:j]=r**2*v[left]**2-2/x[left]
        for col,h0 in enumerate((10,23)):
            masspp,curves=src['real%d_%d'%(h0,h)]
            mass[j+col]=masspp/1.e6
            r=fieldmass(curves,1,.0000002)[0]
            y[j+col]=r**2*v[left]**2-2/x[left]
        speed=b/(1+mass)*(1-loss)
        def price(Y):
            delta=np.r_[Y[i:j],Y[-1]][None,:]-Y[1:i,None]
            q=np.minimum(0,(delta/d).min(axis=1))-low_guard
            merged=np.minimum(q[:-1],q[1:])
            v0=(Y[2:i]-Y[0])/a[1:]
            q0=min((Y[-2]-Y[0])/.1,v0.min())-low_guard
            return np.r_[q0,merged]
        def pay(q):
            return np.r_[q[0],q[1],np.minimum(q[1:-1],q[2:]),q[-1]]
        def rhs(row,Y,qq):
            r1,r2,r3,r4,_,_=row
            cyc=Y+r4
            cross=r3+r2*cyc
            ss=2*np.sqrt((speed+cross)*(speed-cross))+amp
            assert np.isfinite(ss).all()
            ss[:i]+=qq*b/c/np.sqrt(cyc[:i])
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
            for ii in range(3):
                yn,ra,rb=run(q)
                q=np.minimum(q,price(yn))
            yn,ra,rb=run(q)
            coeff=np.column_stack([scalars(H[t],y,ra),scalars(H[t+1],yn,rb)])
            tri=np.rint(coeff*1.e15).astype('int64').tolist()
            if stage:
                assert all(abs(r[0]-s[2])<10 for r,s in zip(tri,stage[-1][1]))
                for r,s in zip(tri,stage[-1][1]):r[0]=s[2]
            elif out:
                assert all(abs(r[0]-s[2])<10 for r,s in zip(tri[:i],out[-1][-1][1][:i]))
                for r,s in zip(tri[:i],out[-1][-1][1][:i]):r[0]=s[2]
            stage.append([np.floor(q*1.e9).astype('int64').tolist(),tri])
            y=yn
        out.append(stage)
    print(which,V*np.sqrt(y[0]),flush=True)
    return out
if __name__=='__main__':
    for w0 in ('weak','strict'):
        d=make(w0,*map(float,sys.argv[1:]))
        Path('two-'+w0+'.json.gz').write_bytes(gzip.compress(json.dumps(d,separators=(',',':')).encode(),mtime=0))
