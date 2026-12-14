"""Rational stability extension for the 83 tests in check_all.py.

Requires the zero-deficit disk and initialization tests on the SAME files.
This file certifies the changes relative to those tests. See THEOREM.md.
There is no sampling of the curve, the mass breakpoint or the deficit.
"""
import csv,gzip,hashlib,json,sys
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import intervals as B,second as P
from check_all import validate
if not __debug__:raise RuntimeError('Assertions required')
b,cl,ch=B.b,B.cl,B.ch
eta=Q('.016');dmax=Q('.5');tmax=Q('.357');hmax=Q('.23')
low=Q('1.0005');high=Q('1.003');sm=Q('1.0001');up=Q('1.001')
drmax=Q('.02');k0=2842;N=4096
def coefficients(g=eta,d=dmax):
    assert d==Q('.5') and 0<g and 62<cl and cl**2<B.c2<ch**2
    assert 1/Q('1.01')+d/(2*cl)<1   # Small h, high disk used on common path
    assert low-g*d*tmax/8>sm>1
    assert 1-tmax*11/8>0
    # Lower bound on sqrt(V) times the parallel acceleration.
    assert 5-11*(high**2-1)-high*drmax*12-g*d*(high+tmax*drmax)-b/(2*cl)*(up**2-1)*12/Q('.01')>4
    # Bound on its derivative in the deficit is r*A + tau*B.
    A=-g+b/(2*cl)
    H=g*drmax+2*g*g*d*(1+tmax*11/8)/8-b*g/(2*ch*hmax)
    assert A<0 and H<0
def geometry(ref):
    assert len(ref['knots'])==N+1
    h=Q(ref['duration'])/N
    assert 0<(N-k0)*h<tmax
    u=B.parse(ref['knots'][k0:],5)
    v=P.table(ref['knots'][k0:],5)
    t=P.rat(ref['duration'])/N
    for i,(l,r) in enumerate(zip(u,u[1:])):
        x,p,f,w,g=B.arc(l,r,h)
        V=p*p+w*w
        C=p*f+w*g
        D=x*x*(w*f-p*g)-x*w*V
        assert all(z.pos() for z in (x,w,V-8,12-V,11-C,11+C,(C-5)*x*x+p,-w-D*(sm*sm))),i
        X,U,W=P.hermite(v[i],v[i+1],t)
        dU,dW=U.derivative()/t,W.derivative()/t
        S=(U**2+W**2)
        T=S.derivative()/(2*t)
        K=X*(X*(U*dW-W*dU)+S*W)
        assert all(P.pos(z) for z in (X,W,S-8,12-S,T+11,11-T,U-X**2*(5-T),K*P.rat('1.0001')**2-W)),i
    x,p,_,w,_=u[-1]
    assert x==1 and p>0
    return h,p*p+w*w
def scales(obj,h,short):
    k=k0
    last=None
    for stage in obj['stages']:
        assert stage['k']==k
        seq=B.parse(stage['scales'],4)
        assert len(seq)>=2 and (last is None or seq[0][0]==last)
        for l,r in zip(seq,seq[1:]):
            a,ad,c,cd=l
            u,ud,v,vd=r
            q=(a,a+h*ad/3,u-h*ud/3,u)
            assert all(low<e<high for e in q)
            assert all(abs(q[i+1]-q[i])*3<h*drmax for i in range(3))
            if short:
                assert a==c and ad==cd and u==v and ud==vd
            else:
                assert all(0<e<up for e in (c,c+h*cd/3,v-h*vd/3,v))
            k+=1
        last=seq[-1][0]
    assert k==N
    return last
def endpoint(r,V,goal):
    assert r>1 and 8<V<12
    sq=(r*r*V-2)*B.mu*10**24/B.R
    assert sq>goal*goal
    return isqrt(sq.numerator//sq.denominator)
def audit(path):
    plan=[tuple(map(int,row.split(','))) for row in Path('plan.csv').read_text().splitlines()]
    validate(plan)
    assert len(plan)==83 and plan[0]==(0,10000)
    with open(path) as f:rows=list(csv.DictReader(f))
    assert len(rows)==len(plan)
    coefficients()
    ref=json.load(open('improved.json'))
    h,V=geometry(ref)
    print('COMMON_CURVE_BOTH_BASES',N-k0,flush=True)
    mid=[];end=[]
    for i,((a,c),data) in enumerate(zip(plan,rows)):
        assert (i,a,c)==tuple(int(data[e]) for e in ('index','h_lo_ppm','h_hi_ppm'))
        payload=Path(f'segments/part{i:03d}.json.gz').read_bytes()
        assert hashlib.sha256(payload).hexdigest()==data['sha256']
        assert int(data['outgoing_pieces'])==N-k0
        test=json.loads(gzip.decompress(payload))
        r=scales(test,h,not i)
        goal=1731092100000 if c<0 else 1731007322000
        mid.append(endpoint(r,V,goal))
        assert mid[-1]==int(data['floor_nm_s'])
        r05=r if i==0 else r-eta*dmax*h*(N-k0)/V
        end.append(endpoint(r05,V,goal-711500000))
    # Concavity in the deficit yields the chord between these strict minima.
    assert Q('1731.092100')-Q('1.423')*Q('.2225')>Q('1730.775385')
    assert Q('.2225')*2/hmax>Q('1.9347')
    print('AT_ZERO_NM_S',min(mid),mid[-1])
    print('AT_ONE_HALF_NM_S',min(end),end[-1])
    print('SECANT_PASS',len(rows),len(rows)*(N-k0),'epsilon <= 1/2, loss <= 1.423 * epsilon')
def reject(label,f):
    try:f()
    except (AssertionError,ValueError,TypeError):
        print('REJECT',label)
        return
    raise RuntimeError(label)
def mutations():
    reject('excessive-deficit',lambda:coefficients(d=Q('0.51')))
    reject('insufficient-decay',lambda:coefficients(g=Q('.0159')))
    reject('spurious-speed',lambda:endpoint(Q('1.002'),Q('9'),2000000000000))
    h=Q(json.load(open('improved.json'))['duration'])/N
    def failure(tag,j,x):
        obj=json.load(gzip.open('segments/part001.json.gz'))
        obj['stages'][0]['scales'][4][j]=x
        reject(tag,lambda:scales(obj,h,False))
    failure('dry-jump',0,'1.004')
    failure('dry-derivative',1,'0.0201')
    failure('high-bump',3,'100')
    print('SECANT_NEGATIVE_PASS',6)
if __name__=='__main__':
    mutations()
    audit(sys.argv[1] if len(sys.argv)>1 else 'results/hinges.csv')
