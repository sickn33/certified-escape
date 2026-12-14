"""Independent power-basis proof over the unit time and parameter square.
Use endpoint Taylor conditions, then a rational change of basis in two variables.
"""
from flint import fmpq as Q,fmpq_poly as P,fmpz_mat as Mat
from fractions import Fraction
from math import comb,lcm
from functools import lru_cache
import json
from pathlib import Path
if not __debug__:raise RuntimeError('No optimized mode')
def rat(x):
    q=Fraction(x)
    return Q(q.numerator,q.denominator)
S=53
tau=P([0,1]);lam=tau**S
def one_piece(a,b,h):
    r,u,s,w,v=a;R,U,B,W,V=b
    p=h*u;q=s*h*h/2
    dx=R-r-p-q;dy=U*h-p-2*q;dd=B*h*h-2*q
    x=[r,p,q,10*dx-4*dy+dd/2,-15*dx+7*dy-dd,6*dx-3*dy+dd/2]
    t=[w,h*v,3*(W-w)-h*(2*v+V),2*(w-W)+h*(V+v)]
    # Independently impose all ten endpoint conditions on the polynomial coefficients.
    for j,L in enumerate((x,t)):
        for k in range(3-j):
            goal=b[k+3*j]*h**k
            assert k<3 and sum((1,1,2)[k]*comb(i,k)*d for i,d in enumerate(L))==goal
            assert L[k]*(1,1,2)[k]==a[k+3*j]*h**k
    return x,t
@lru_cache(None)
def convert(n):
    D=lcm(*(comb(n,j) for j in range(n+1)))
    return Mat([[comb(i,j)*(D//comb(n,j)) if j<=i else 0 for j in range(n+1)] for i in range(n+1)])
def certify(p,n,d):
    assert 0<=n<S and p.degree()<=S*d+n and p.denom()>0
    v=p.numer().coeffs()
    v+= [0]*(S*(d+1)-len(v))
    assert not any(any(v[S*j+n+1:S*j+S]) for j in range(d+1))
    A=Mat([v[S*j:S*j+n+1] for j in range(d+1)])
    C=convert(d)*A*convert(n).transpose()
    assert min(C.entries())>0
from math import isqrt, factorial
import gzip,sys
R=Q(6578137,1000)*Q(14056362666731277,10**14)
mu=Q(39860044,100)
b=Q(1888,10**6*2028)*R**2/mu
c=Q(6258262,100000)
assert c**2*mu<R*(Q(980665,100000)*4190/1000)**2
G=Q(9999,10**7)
J=[2842,2950,3120,3380,3700,4096]
def lower(v):
    assert v>0
    return Q(isqrt(int(v.numerator)*10**36//int(v.denominator)),10**18)
@lru_cache(None)
def cardinal(n,i):
    a=P([1])
    for j in range(n+1):
        if j!=i:a=a*(tau*n-j)/(i-j)
    return a
def fit(vals):
    return sum((cardinal(len(vals)-1,i)*v for i,v in enumerate(vals)),P([0]))
def spread(l):
    return sum((lam**i*x for i,x in enumerate(l.coeffs())),P([0]))
def tensor(rows):
    return sum((tau**i*spread(fit(t)) for i,t in enumerate(zip(*rows))),P([0]))
def load():
    rd=lambda f:json.loads(gzip.decompress(Path(f).read_bytes()))
    raw=json.loads(Path('improved.json').read_text())
    knots=[[rat(q) for q in x] for x in raw['knots']]
    dt=rat(raw['duration'])/4096
    assert len(knots)==4097 and dt>0 and knots[0][:2]==[Q(99999999,10**8),0]
    return rd('joins.json.gz'),knots,dt
def params(data,name):
    if name.startswith('real'):
        pp,arc=data[name]
        extra=Q(pp,10**6)
        assert Q(int(name[4:6]),100)<extra<Q(int(name[4:6]),100)+Q(1,200)
        assert len(arc)==1
    else:
        arc=data[name];extra=Q(23 if name.startswith('late') else 10,100)*lam
        assert len(arc)==(7 if name.startswith('late') else 5)
    T=fit([rat(row[0]) for row in arc])
    K=fit([rat(row[0])*rat(row[1]) for row in arc])
    return extra,arc,T,K
def launch(data,knots,name,subset=None):
    k=J[0] if name in ('strict','weak') else J[int(name[-1])]
    extra,curves,T0,K=params(data,name)
    T=spread(T0);d=len(curves)-1;N=768
    W=spread(fit([rat(a[0])*rat(a[2][0][3]) for a in curves]))
    certify(T-Q(7,10),0,d);certify(Q(6,5)-T,0,d);certify(spread(K),0,d)
    certify(W-Q(502,1000)*T,0,d);certify(Q(3,5)*T-W,0,d)
    certify(Q(28,100)-extra-T*(b/c),0,max(d,1))
    refs=[]
    for t,r,v in curves:
        t=rat(t);r=rat(r)
        assert len(v)==N+1
        a=[]
        for i,row in enumerate(v):
            x,p,z,w,h=map(rat,row)
            if i==0:x,p=Q(99999999,10**8),Q(0)
            if i==N:x,p,w=knots[k][0],r*knots[k][1],r*knots[k][3]
            a.append([x,p*t,z*t*t,w*t,h*t*t])
        refs.append(a)
    for i in (range(N) if subset is None else subset):
        xp,wp=zip(*(one_piece(a[i],a[i+1],Q(1,N)) for a in refs))
        def deriv(ar):
            return [[(j+1)*v*N for j,v in enumerate(q[1:])] for q in ar]
        x=tensor(xp);p=tensor(deriv(xp));f=tensor(deriv(deriv(xp)))
        w=tensor(wp);g=tensor(deriv(wp))
        certify(x-Q(6378137,1000)/R,5,d);certify(1-x,5,d);certify(w,3,d)
        mass=1+extra
        if not name.startswith('late'):mass=mass+T*(N-i-tau)*(b/(c*N))
        F=x*x*T*T
        ar=x*(x*f-w*w)+T*T
        at=x*(x*g+w*p)
        rem=(b*F)**2-mass**2*(ar**2+at**2)
        if name=='strict':
            dx=ar*p+at*w
            certify(dx,18,4*d)
            # An independently chosen rational lower approximation of 1/sqrt(p^2+w^2).
            ref=lower(refs[0][i][1]**2+refs[0][i][3]**2)
            rest=(rem-(mass*F*G/2)**2)*(ref**2+p**2+w**2)+mass**2*F*G*dx*(2*ref)
            certify(rest,36,12*d)
        else:
            certify(rem,28,10*d if d else 0)
    return name,len(curves),N
def load_launch(name):
    D,U,T=load()
    return launch(D,U,name)
def alljoins(jobs):
    from concurrent.futures import ProcessPoolExecutor
    names=['strict','weak']+[k+str(j) for j in range(5) for k in ('late','real10_','real23_')]
    with ProcessPoolExecutor(jobs) as pool:
        result=list(pool.map(load_launch,names))
    assert len(result)==17 and sum(e[2] for e in result)==13056
    print('ALT_INITIAL_PASS',sum(e[2] for e in result),sum(e[1] for e in result),flush=True)
def coeff(z,n):
    assert z.degree()<=n
    q=convert(n)*Mat([[z.numer()[k]] for k in range(n+1)])
    D=z.denom()*convert(n)[0,0]
    return [Q(v,D) for v in q.entries()]
def startproof(data,first,mode,j,dt):
    # Work with power coefficients. Restrict parameters by direct substitution.
    if j==0:
        low=first[0][0]
        assert low<=first[1][0]
    bands=[('late'+str(j),22,23)]
    if not j:bands.append((mode,1,20))
    for name,i,n in bands:
        m,f,T,K=params(data,name)
        for k in range(n):
            rb=(Q(first[i+k][0])*(1-tau)+Q(first[i+k+1][0])*tau)/10**15
            a=(tau+k)/n
            margin=K(a)**2-rb*T(a)**2
            certify(margin,2*(len(f)-1)+1,0)
    caps=[]
    for i,l in enumerate((10,23)):
        a,ar,T,K=params(data,'real%d_%d'%(l,j))
        assert K(0)**2*10**15>=T(0)**2*first[46+i][0]
        assert (a-Q(l,100))*c*Q(17,20)>=dt*b*(J[j+1]-J[j])
        caps.append(1+a)
    return caps
def rectangle(poly,q):
    # A complete set of vertex checks on each intersection of the two interval meshes.
    # Work with integer ordinary Bernstein ordinates on a common denominator.
    e=[coeff(y,11) for y in poly]
    base=200*10**9
    D=lcm(base,*(int(v.denominator) for row in e for v in row))
    d=[[int(v*D) for v in row] for row in e]
    z=[k*(D//base) for k in q]
    for k in range(12):
        c=[r[k] for r in d]
        assert c[46]-c[0]>=20*z[0]
        assert all(c[j+1]>=c[0]+j*z[0] for j in range(21))
        for seg in range(20):
            a=z[seg+1]
            for i in [seg,seg+1]:
                y=c[i+1]-a*i
                assert c[47]-46*a>=y
                assert all(c[22+j]-2*j*a>=y for j in range((i+1)//2,24))
                if i%2:assert c[22+i//2]+c[23+i//2]>=2*c[i+1]
def compare(which,sel=None):
    data,ref,dt=load()
    rows=json.loads(gzip.decompress(Path('two-'+which+'.json.gz').read_bytes()))
    assert which in ('strict','weak') and len(rows)==len(J)-1
    prev=None;examined=0
    for s,(left,right) in enumerate(zip(J,J[1:])):
        assert len(rows[s])==right-left
        caps=startproof(data,rows[s][0][1],which,s,dt)
        for k,(q,batch) in enumerate(rows[s],start=left):
            assert len(q)==21 and len(batch)==48 and all(isinstance(z,int) and z<=0 for z in q)
            if prev:
                upto=22 if k==left else 48
                assert [z[2] for z in prev[:upto]]==[z[0] for z in batch[:upto]]
            prev=batch
            if sel is not None and k not in sel:continue
            X,W=map(P,one_piece(ref[k],ref[k+1],dt))
            U=X.derivative()/dt
            A=U.derivative()/dt
            H=W.derivative()/dt
            V=U*U+W*W
            certify(X-Q(6378137,1000)/R,5,0)
            assert max(coeff(X,5))<=1
            certify(U,4,0);certify(W,3,0)
            vmin=lower(min(coeff(V,8)))
            certify(16-V,8,0)
            z=[]
            for j,(r,a,s1,s2) in enumerate(batch):
                if j==0:h=0;limit=b;rate=q[0]
                elif j<22:
                    h=Q(1,200);limit=b*(1-h*h/4)/(1+(j-1)*h)
                    rate=min(q[l+1] for l in (j-2,j-1) if 0<=l<20)
                elif j<46:
                    h=Q(1,100);limit=b*(1-h*h/4)/(1+(j-22)*h);rate=0
                else:h=0;limit=b/caps[j-46];rate=0
                d=s1-r
                R0=P([Q(r),a*dt,3*d-dt*(2*a+s2),-2*d+dt*(a+s2)])/10**15
                assert R0(1)==Q(s1,10**15) and R0.derivative()(1)*10**15==dt*s2
                minimum=lower(min(coeff(R0,3)))
                assert minimum>Q(17,20)
                vel=R0.derivative()/(2*dt)
                Rr=X*X*(R0*A+vel*U)-R0*X*W**2+1
                Rt=X*X*(R0*H+vel*W)+R0*U*X*W
                certify(Rr*U+Rt*W-X**2/200,20,0)
                cst=-Q(rate,10**9)*b/(2*c*minimum)
                if which=='strict' and j<46:cst-=G*vmin/2
                ar=V*Rr+X*X*cst*U
                at=V*Rt+X*X*cst*W
                # Squared norm after clearing V and both geometric denominators.
                certify((X**2*V*limit)**2-ar**2-at**2,48,0)
                z.append(R0*V)
            rectangle(z,q);examined+=1
        if sel is None:print('ALT_STAGE',which,s,examined,flush=True)
    assert ref[-1][0]==1 and ref[-1][1]>0
    val=(Q(prev[0][2],10**15)*(ref[-1][1]**2+ref[-1][3]**2)-2)*mu*10**24/R
    out=isqrt(int(val.numerator//val.denominator))
    if sel is None:
        assert examined==1254
        print('ALT_PAIR_PASS',which,examined,out,flush=True)
    else:print('TEST',which,examined,out)
    return out
if __name__=='__main__':
    if 'init' in sys.argv:alljoins(int(sys.argv[-1]))
    for tag in ('weak','strict'):
        if 'test' in sys.argv:compare(tag,{2842,2900,3000,3311,3380,4000,4095})
        elif tag in sys.argv or 'all' in sys.argv:compare(tag)
