"""Exact lower envelope for every clock limit from 1/20 to 3/25 (inclusive).
Rows use time Bernstein coefficients. Columns interpolate 5 duration samples,
and are not assumed to be Bernstein coefficients without a basis change.
"""
from tensor import *
import gzip
R=F('6578.137')*F('140.56362666731277')
mu=F('398600.44')
b=F('.001888')*R*R/(2028*mu)
c=F('62.58262')
assert c*c*mu<F('41.0898635')**2*R
NF=F('1.0000001')
XA=F('.99999999')
N=192
def speed(t):
    z=(100*t-5)*F(1,7)
    return F('816.96')+z*(F('215.815')+z*(F('-11.308')+z*F('2.258')))
def load():
    raw=Path('results/paths-20-48.json.gz').read_bytes()
    obj=json.loads(gzip.decompress(raw))
    assert set(obj)==set(map(str,range(20,49)))
    return {int(i):[(F(s['duration']),[list(map(F,row)) for row in s['knots']]) for s in a] for i,a in obj.items()}
def controls(a,d,h):
    r,p,f,w,g=a;R,P,F2,W,G=d
    return ([r,r+h*p/5,r+2*h*p/5+h*h*f/20,R-2*h*P/5+h*h*F2/20,R-h*P/5,R],
            [w,w+h*g/3,W-h*G/3,W])
def onevar(vals):
    return apply([[v] for v in vals])
def audit(sets,j,subset=None):
    rows=[sets[i] for i in range(j,j+5)]
    for i,parts in enumerate(rows):
        (d,a),(t,z)=parts
        assert t==F(i+j,400) and len(a)==len(z)==N+1
        assert a[0][0]==XA and a[0][1]==0
        assert a[-1][1]==z[0][1]==0 and a[-1][0]==z[0][0] and a[-1][3]==z[0][3]
        assert z[-1][0]==1
    t=B([[F(j,400)],[F(j+4,400)]])
    d=onevar([v[0][0] for v in rows])
    assert d.pos() and (F('.56')-d-t).pos()
    initial=onevar([v[0][1][0][3] for v in rows])
    assert (initial-F('1.5')).pos() and (F('1.667')-initial).pos()
    wmax=F('1.667')
    assert (wmax*wmax/XA-1/XA**2)**2+((wmax-1)*F(2,3))**2<(b/(1+b*F('2.06')/c))**2
    assert 1<1/XA<F('1.5')**2 and F('.56')<F('1.166')
    # The common full-power spiral and waiting time use the mission proof.
    assert speed(F(1,20))>0 and F('215.815')-2*F('11.308')>0
    count=0
    for side in (0,1):
        H=(t if side else d)*F(1,N)
        pieces=range(N) if subset is None else subset
        for k in pieces:
            pairs=[controls(a[k],a[k+1],dur/N) for row in rows for dur,a in [row[side]]]
            x=apply([p[0] for p in pairs]);w=apply([p[1] for p in pairs])
            p=x.diff()
            assert (x-F('6378.137')/R).pos() and w.pos(),('surface',j,side,k)
            if side==0:
                assert (1-x).pos(),('early',j,k)
            elif k==0:
                assert all(p.v[L*i]==0 and all(p.v[L*i+r]>0 for r in range(1,p.n+1)) for i in range(p.d+1))
            else:assert p.pos(),('direction',j,k)
            M=NF+(b/c)*(H*B([[N-k,N-k-1]])+(0 if side else t))
            Ar=p.diff()*x*x+(1-x*w*w)*H*H
            At=x*H*(x*w).diff()
            h2=x*x*H*H
            Q=(b*b)*h2*h2-M*M*(Ar*Ar+At*At)
            assert Q.pos(),('force',j,side,k)
            count+=(Q.d+1)*(Q.n+1)
            if side and k==N-1:
                def last(q):return B([[F(int(q.v[i*L+q.n]),q.s*comb(q.d,i))] for i in range(q.d+1)])
                u=last(p);v=last(w);lo=speed(t)
                assert ((u*u+(v*v-2)*H*H)*mu*10**6-R*H*H*lo*lo).pos(),('speed',j)
    return count
def verify():
    data=load();count=0
    for j in range(20,48,4):
        count+=audit(data,j)
        print('LOWER_TILE',j,j+4,count,flush=True)
    print('LOWER_RANGE',7*2*N,count,flush=True)
if __name__=='__main__':verify()
