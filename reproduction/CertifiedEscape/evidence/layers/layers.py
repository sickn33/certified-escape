"""Trace obstruction with two free mass interfaces. Only exact arithmetic affects acceptance."""
from univariate import *
import joins,hashlib,gzip,json,sys
D=10**15
Q0=10**9
J=joins.J
assert b==joins.b and mu==joins.mu and cl==joins.cl and R==joins.R and cl**2<c2
def sqlo(q):
    assert q>0
    return Q(isqrt(q.numerator*D*D//q.denominator),D)
def small(v):
    return min(Q(int(v.V[k]),v.D*comb(v.n,k)) for k in range(v.n+1))
def join(data,u,which,stage,tau,first):
    a=first[1]
    def enter(tag,idx,count):
        k,m,sp,t,r,T,A,mass=joins.prep(data,u,tag)
        assert k==J[stage]
        if count==1:
            h=Q(int(tag[4:6]),100)
            assert m>=h+b*tau/(Q('.85')*cl)
            assert (A*A-T*T*Q(a[idx][0],D)).pos()
            return 1+m
        assert m==(Q('.23') if idx==22 else Q('.1'))
        for i in range(count-1):
            l,r=Q(i,count-1),Q(i+1,count-1)
            lo=joins.restrict(T,l,r);hi=joins.restrict(A,l,r)
            assert hi.pos() and lo.pos()
            required=joins.B([[Q(a[idx+i+j][0],D)] for j in (0,1)])
            assert (hi*hi-lo*lo*required).pos(),(tag,'initial',i)
    if stage==0:
        enter(which,1,21)
        assert 0<a[0][0]<=a[1][0]
    enter('late'+str(stage),22,24)
    return [enter('real%d_%d'%(i,stage),j,1) for i,j in [(10,46),(23,47)]]
def shape(row):
    q,a=row
    assert len(q)==21 and all(type(y) is int and -30*Q0<y<=0 for y in q)
    assert len(a)==48 and all(len(z)==4 and all(type(x) is int and abs(x)<100*D for x in z) for z in a)
def link(prev,row,reset):
    if prev is None:return
    num=22 if reset else 48
    assert all(prev[1][i][2]==row[1][i][0] for i in range(num))
def slopes(Y,q):
    # All polynomials have the same degree. Bracket every ordinate outward by 10^-15.
    assert len(Y)==48 and all(z.n==11 for z in Y)
    y=[[int(z.V[k])*D//(z.D*comb(11,k)) for k in range(12)] for z in Y]
    assert D==5000*200*Q0
    for k in range(12):
        c=[r[k] for r in y]
        assert min(c[1+i]-5000*q[0]*i for i in range(21))>=c[0]+1
        assert c[46]>=c[0]+1+5000*q[0]*20
        # The two parameter widths are 1/200 and 1/100. Check endpoints on the diagonal too.
        high=c[22:46]
        for i in range(21):
            y1=c[1+i]+1
            if i%2==0:assert high[i//2]>=y1
            else:assert high[i//2]+high[i//2+1]>=2*y1
            # At a wet mesh point use the less negative adjacent slope, so the estimate
            # holds for BOTH incident rectangles on the side h2 >= h1.
            h=5000*max(q[max(1,i)],q[min(20,i+1)])
            assert c[47]>=y1+h*(46-i)
            assert all(high[j]>=y1+h*(2*j-i) for j in range((i+1)//2,24))
def certify_piece(q,a,dt,ref,amp,caps):
    x,p,f,w,g=ref
    V=p*p+w*w
    assert (x-joins.start).pos() and w.pos() and p.pos() and (16-V).pos() and V.pos()
    x2=x*x
    C=p*f+w*g
    D0=x2*(w*f-p*g)-x*w*V
    vm=sqlo(small(V));assert vm>2
    er=[]
    acc=[Q(1)]+[(1+Q(i,200))/(1-Q(1,4*200**2)) for i in range(21)]+[(1+Q(i,100))/(1-Q(1,4*100**2)) for i in range(24)]+caps
    charge=[q[0]]+[min(q[max(i,1)],q[min(i+1,20)]) for i in range(21)]+[0]*26
    for j,(row,n,h) in enumerate(zip(a,acc,charge)):
        r=cubic(*(Q(v,D) for v in row),dt)
        er.append(r*V)
        rl=sqlo(small(r));assert rl>Q('.85')
        # Upper bound on the positive parallel force, after removing the slope and the boost.
        A=x2*(r.dt(dt)*V*Q(1,2)+r*C)+p
        N=D0*r+w
        assert (A-Q('.01')*x2).pos()
        paid=amp if j<46 else 0
        high=A+x2*(-b*Q(h,Q0)/(2*cl*rl)-paid*vm/2)
        assert (x2*x2*V*(b/n)**2-high*high-N*N).pos(),('disk',j)
    slopes(er,q)
def verify(which,select=None):
    assert which in ('strict','weak')
    joins.support()
    data,u=joins.read()
    path=json.loads(Path('improved.json').read_text())
    dt=Q(path['duration'])/4096;assert dt>0
    ref=[list(map(Q,v)) for v in path['knots']]
    raw=Path('two-'+which+'.json.gz').read_bytes()
    proposal=json.loads(gzip.decompress(raw))
    assert len(proposal)==5
    prev=None;examined=0
    eta=joins.eta if which=='strict' else 0
    assert 0<=eta<Q('.001')
    for s,(k,l) in enumerate(zip(J,J[1:])):
        block=proposal[s]
        assert len(block)==l-k
        caps=join(data,u,which,s,(l-k)*dt,block[0])
        for z,row in enumerate(block):
            shape(row);link(prev,row,z==0);prev=row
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
    y=Q(prev[1][0][2],D)*(ref[-1][1]**2+ref[-1][3]**2)-2
    a=10**24*mu*y/R
    val=isqrt(a.numerator//a.denominator)
    if select is None:
        assert examined==1254
        print('PAIR_PASS',which,examined,48*examined,val,hashlib.sha256(raw).hexdigest(),flush=True)
    else:print('SMOKE',which,examined,val)
    return val
if __name__=='__main__':
    for w in ('weak','strict'):
        if w in sys.argv or 'all' in sys.argv or 'smoke' in sys.argv:
            verify(w,None if 'smoke' not in sys.argv else set(range(2842,4096,53))|set(J)|{4095,2949,3119,3379,3699})
