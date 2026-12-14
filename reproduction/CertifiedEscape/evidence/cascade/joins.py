"""Exact lower comparisons on compact intervals of three arbitrary mass interfaces."""
from tensor import *
import gzip,sys,math
R=F('6578.137')*F('140.56362666731277');mu=F('398600.44')
b=F('.001888')*R**2/(2028*mu);cl=F('62.58262');ni=F(3228,2028);xa=F('.99999999')
J=(1560,2040,2520,2842,3120,3380,3700,4096)
start=F('6378.137')/R
eta=F('.0009998')
br=F('41.0898635')**2*R/mu
assert cl**2<br<F('62.582621')**2
def support():
    # The launch lemma in hinge/THEOREM.md permits p=0 at xa with all these speeds and masses.
    from math import isqrt
    assert b>ni*F('1.12') and F('.5')+F('.4')<F('1.12')
    v2=F('140.56362666731277')
    assert F('11.85')**2<v2<F('11.86')**2
    assert F('10.84')<F('11.85')-F('1.00001') and 1<1/xa<F('1.00001')**2
    assert F('6')*F('.2')**2+4*F('.2')**2/F('10.84')<F('.4')
    assert (1/xa**2-F('.502')**2/xa)**2+F('.5')**2<F('1.12')**2
    assert (F('1.00001')-F('.502'))*2<1
    assert F('10.86')+F('.8')+F('1.12')<F('13.02')
    u=F('13.02')/62
    assert F('1.28')*(1+u+u*u/(2*(1-u/3)))<F('1.585')
    assert 2*F('11.86')*F('.0001')*v2<F('.34')
    assert F('.34')**2+F('.5')**2<1
    assert F('.0004')<62*(1-F('1.585')/ni)
def read():
    raw=json.loads(Path('improved.json').read_text())
    assert len(raw['knots'])==4097
    u={k:list(map(F,raw['knots'][k])) for k in (*J,0)}
    assert u[0][0]==xa and u[0][1]==0
    data=json.loads(gzip.decompress(Path('openings.json.gz').read_bytes()))
    assert set(data)==set(tags())
    return data,u
def tags():
    return [t+str(k) for k in range(7) for t in ('weak','strict','late','real06_','real10_','real23_')]
def prep(data,u,tag):
    assert tag in tags()
    k=J[int(tag[-1])]
    spec=data[tag]
    if tag.startswith('real'):
        assert isinstance(spec[0],int)
        m=F(spec[0],10**6)
        low=F(int(tag[4:6]),100)
        assert low<m<low+F('.006')
        spec=spec[1];mass=B(m);expected=1
    elif tag.startswith('late'):
        m=F('.23');mass=B([[0],[m]]);expected=7
    else:
        m=F('.1');mass=B([[0],[m]]);expected=7
    assert len(spec)==expected
    t=[F(a[0]) for a in spec];rho=[F(a[1]) for a in spec]
    assert all(len(q)==3 and len(q[2])==769 for q in spec)
    assert all(len(row)==5 for q in spec for row in q[2])
    T=apply([[t0] for t0 in t])
    A=apply([[t0*s0] for t0,s0 in zip(t,rho)])
    W=apply([[F(a[2][0][3])*tt] for tt,a in zip(t,spec)])
    assert (T-F('.4')).pos() and (F('1.2')-T).pos() and A.pos()
    assert (W-F('.502')*T).pos() and (F('.6')*T-W).pos()
    assert (F('1.28')-(1+mass+b*T*(1/cl))).pos()
    return k,m,spec,t,rho,T,A,mass
def endpoints(u,k,spec,t,rho,r):
    out=[]
    for d,sc,source in zip(t,rho,spec):
        x,p,f,w,g=map(F,source[2][r])
        if r==0:x,p=xa,F(0)
        if r==768:x,p,w=u[k][0],sc*u[k][1],sc*u[k][3]
        out.append((x,p*d,f*d*d,w*d,g*d*d))
    return out
def one_piece(a,c):
    x,p,f,w,g=a;X,P,G,W,H=c
    return [x,x+p/3840,x+p/1920+f/11796480,X-P/1920+G/11796480,X-P/3840,X],[w,w+g/2304,W-H/2304,W]
def check(data,u,tag,bound=None):
    k,m,spec,t,rho,T,A,mass=prep(data,u,tag)
    prev=endpoints(u,k,spec,t,rho,0)
    N=768
    nodes=0
    for i in range(N):
        if bound is not None and i not in bound:continue
        prev=endpoints(u,k,spec,t,rho,i)
        new=endpoints(u,k,spec,t,rho,i+1)
        X,U=[apply(q) for q in zip(*[one_piece(a,c) for a,c in zip(prev,new)])]
        P=X.diff()*N
        assert U.pos() and (X-start).pos() and (1-X).pos(),(tag,'radius',i)
        M=1+mass
        if not tag.startswith('late'):M=M+b*T*B([[F(N-i,N),F(N-i-1,N)]])*(1/cl)
        D=X*X*P.diff()*N-X*U*U+T*T
        H=X*(X*U).diff()*N
        A0=X*X*T*T
        val=A0*A0*b*b-M*M*(D*D+H*H)
        if tag.startswith('strict'):
            # Rational upper bound on the time-normalized speed. Check both the sign and the bound.
            hi=B([[F(str(round(1.006*max(math.hypot(float(p[1]),float(p[3])) for p in (prev[z],new[z])),8)))] for z in (0,-1)])
            assert hi.pos() and (hi*hi-P*P-U*U).pos(),(i,'upper speed')
            dot=D*P+H*U
            assert dot.pos(),(i,'projection')
            val=(val-M*M*A0*A0*(eta*eta/4))*hi+eta*M*M*A0*dot
        assert val.pos(),(tag,'command',i,val.n,val.d)
        nodes+=(val.n+1)*(val.d+1)
    return tag,nodes
@lru_cache(None)
def source():return read()
def task(tag):
    return check(*source(),tag)
if __name__=='__main__':
    import math
    support()
    if sys.argv[1]=='all':
        import concurrent.futures as cf
        with cf.ProcessPoolExecutor(int(sys.argv[2])) as pool:
            rows=list(pool.map(task,tags()))
        for r in rows:print(*r)
        print('JOINS_PASS',sum(r[1] for r in rows))
    else:
        data,u=read()
        for tag in sys.argv[1:]:
            print(check(data,u,tag,set(range(0,768,67))|{1,2,767,765}),flush=True)
