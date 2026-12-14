"""Seven dry comparisons covering three arbitrary affine mass segments and a flat tail.
All acceptance tests in this program use integers or rational numbers.
"""
from univariate import *
import joins,hashlib,gzip,json,sys
D=10**15
Q0=10**9
J=joins.J
parts=((0,4),(4,6),(6,7),(7,9),(9,12),(12,24))
assert b==joins.b and mu==joins.mu and cl==joins.cl and R==joins.R and cl**2<c2
def sqlo(q):
    assert q>0
    return Q(isqrt(q.numerator*D*D//q.denominator),D)
def small(v):
    return min(Q(int(v.V[k]),v.D*comb(v.n,k)) for k in range(v.n+1))
def join(data,u,which,stage,tau,flags,first,prev):
    a=first[1]
    assert list(map(len,flags))==[24,20]
    assert all(type(f) is int and f in (0,1) for row in flags for f in row)
    def enter(tag,idx,count,den=0,mode=None):
        k,m,sp,t,r,T,A,mass=joins.prep(data,u,tag)
        assert k==J[stage]
        if count==1:
            h=Q(int(tag[4:6]),100)
            assert m>=h+b*tau/(Q('.85')*cl)
            assert (A*A-T*T*Q(a[idx][0],D)).pos()
            return 1+m
        assert m==(Q('.23') if idx==53 else Q('.1'))
        if idx==7:
            for i in range(7):
                if prev is None or prev[1][i][2]<a[i][0]:
                    assert r[0]**2>Q(a[i][0],D)
        for i in range(count-1):
            if mode is not None and not mode[i]:
                assert prev is not None
                assert all(prev[1][j][2]>=a[j][0] for j in (idx+i,idx+i+1)),('continuation',tag,i)
                continue
            l,r=Q(i,den),Q(i+1,den)
            lo=joins.restrict(T,l,r);hi=joins.restrict(A,l,r)
            assert hi.pos() and lo.pos()
            required=joins.B([[Q(a[idx+i+j][0],D)] for j in (0,1)])
            assert (hi*hi-lo*lo*required).pos(),(tag,'initial',idx,i)
    enter(which+str(stage),7,25,40,flags[0])
    enter(which+str(stage),32,21,20,flags[1])
    enter('late'+str(stage),53,24,23)
    return [enter('real%02d_%d'%(i,stage),j,1) for i,j in [(6,77),(10,78),(23,79)]]
def shape(row):
    q,a=row
    assert len(q)==51 and all(type(y) is int and -30*Q0<y<=0 for y in q)
    assert len(a)==80 and all(len(z)==4 and all(type(x) is int and abs(x)<100*D for x in z) for z in a)
def link(prev,row):
    assert all(prev[1][i][2]==row[1][i][0] for i in range(80))
def slopes(Y,q):
    # All polynomials have the same degree. Bracket every ordinate outward by 10^-15.
    assert len(Y)==80 and all(z.n==11 for z in Y)
    y=[[int(z.V[k])*D//(z.D*comb(11,k)) for k in range(12)] for z in Y]
    assert D==2500*400*Q0
    for k in range(12):
        c=[r[k] for r in y]
        for j,(l,r) in enumerate(parts):
            assert min(c[7+i]-2500*q[j]*i for i in range(l,r+1))>=c[j]+1,('dry',j,k)
        assert c[77]>=c[6]+1+2500*q[6]*24,('drycap',k)
        for start,count,nxt,dim,price,scale,cap in [(7,25,32,21,7,2500,78),(32,21,53,24,31,5000,79)]:
            high=c[nxt:nxt+dim]
            for i in range(count):
                y1=c[start+i]+1
                if i%2==0:assert high[i//2]>=y1,('diag',start,i,k)
                else:assert high[i//2]+high[i//2+1]>=2*y1,('diag',start,i,k)
                h=scale*max(q[price+max(0,i-1)],q[price+min(count-2,i)])
                assert c[cap]>=y1+h*(2*(dim-1)-i),('cap',start,i,k)
                assert all(high[j]>=y1+h*(2*j-i) for j in range((i+1)//2,dim)),('charge',start,i,k)
def certify_piece(q,a,dt,ref,amp,caps):
    x,p,f,w,g=ref
    V=p*p+w*w
    assert (x-joins.start).pos() and w.pos() and (16-V).pos() and V.pos()
    x2=x*x
    C=p*f+w*g
    D0=x2*(w*f-p*g)-x*w*V
    vm=sqlo(small(V));assert vm>1
    er=[]
    acc=[Q(1)]*7+[(1+Q(i,h))/(1-Q(1,4*h**2)) for h,n in [(400,25),(200,21),(100,24)] for i in range(n)]+caps
    charge=q[:7]+[min(q[j+max(i-1,0)],q[j+min(i,n-2)]) for j,n in [(7,25),(31,21)] for i in range(n)]+[0]*27
    assert len(acc)==len(charge)==len(a)==80
    for j,(row,n,h) in enumerate(zip(a,acc,charge)):
        r=cubic(*(Q(v,D) for v in row),dt)
        er.append(r*V)
        rl=sqlo(small(r));assert rl>Q('.85')
        A=x2*(r.dt(dt)*V*Q(1,2)+r*C)+p
        N=D0*r+w
        assert (A-Q('.01')*x2).pos()
        high=A+x2*(-b*Q(h,Q0)/(2*cl*rl)-amp*vm/2)
        assert (x2*x2*V*(b/n)**2-high*high-N*N).pos(),('disk',j)
    slopes(er,q)
def verify(which,select=None):
    assert which in ('strict','weak')
    joins.support()
    data,u=joins.read()
    path=json.loads(Path('improved.json').read_text())
    dt=Q(path['duration'])/4096;assert dt>0
    ref=[list(map(Q,v)) for v in path['knots']]
    raw=Path('three-'+which+'.json.gz').read_bytes()
    proposal=json.loads(gzip.decompress(raw))
    assert len(proposal)==7
    prev=None;examined=0
    eta=joins.eta if which=='strict' else 0
    assert 0<=eta<Q('.001')
    for s,(k,l) in enumerate(zip(J,J[1:])):
        flags,block=proposal[s]
        assert len(block)==l-k
        caps=join(data,u,which,s,(l-k)*dt,flags,block[0],prev)
        for z,row in enumerate(block):
            shape(row)
            if z:link(prev,row)
            prev=row
            if select is not None and (k+z) not in select:continue
            base=arc(ref[k+z],ref[k+z+1],dt)
            assert max(Q(int(base[0].V[i]),comb(5,i)*base[0].D) for i in range(6))<=1
            try:certify_piece(*row,dt,base,eta,caps)
            except Exception:
                print('Failed piece',which,k+z,flush=True)
                raise
            examined+=1
        if select is None:print('STAGE',which,k,l,examined,flush=True)
    assert ref[-1][0]==1 and ref[-1][1]>0
    def final(r):
        y=Q(r[2],D)*(ref[-1][1]**2+ref[-1][3]**2)-2
        a=10**24*mu*y/R
        return isqrt(a.numerator//a.denominator)
    floors=[final(r) for r in prev[1][:7]]
    if select is None:
        assert examined==2536
        print('BRANCHES',which,*floors)
        print('CASCADE_PASS',which,examined,80*examined,min(floors),hashlib.sha256(raw).hexdigest(),flush=True)
    else:print('SMOKE',which,examined,min(floors))
    return min(floors)
if __name__=='__main__':
    for w in ('weak','strict'):
        if w in sys.argv or 'all' in sys.argv or 'smoke' in sys.argv:
            verify(w,None if 'smoke' not in sys.argv else set(range(1560,4096,71))|set(J)|{k-1 for k in J[1:]})

