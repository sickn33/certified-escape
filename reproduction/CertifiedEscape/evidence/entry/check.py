"""An obstruction at two incoming states. No reachable launch is used here."""
from pathlib import Path
import hashlib, sys, json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'witness'))
from verify import R,P,hermite,B,C0,C2,NF,RS,RE,MU,isqrt
if not __debug__: raise RuntimeError("Enable assertion checking")
TESTS={'near':('-0.0945',R(2,3),1730797134),'far':('-0.152',R(681,10000),1732419589)}
def griddata(file='best.json'):
    data=Path(file).read_bytes()
    assert hashlib.sha256(data).hexdigest()=='3ee48af8a2be0b887d118162129c6c21f06d72299cb1989dcdcfd2d15eb24aa9'
    return json.loads(data)
def weights(t):
    return [(1-t)*(1-2*t),4*t*(1-t),t*(2*t-1)]
def grid_bound(grid,x,p,w,T):
    # Evaluate both mass endpoints at the same x. The angular enclosure uses
    # a convex hull of Bernstein coefficients over the narrow z interval.
    xs=list(map(R,grid['x']));zs=list(map(R,grid['z']));hg=R(grid['span'])
    assert len(xs)==19 and len(zs)==21 and xs[17]<x<xs[18] and hg==R(.1)
    axis=weights((x-xs[17])/(xs[18]-xs[17]))
    v2=p*p+w*w
    k=isqrt(int(v2*10**40))
    assert k>0 and p<0
    za=p*10**20/k; zb=p*10**20/(k+1)
    assert zs[8]<za<zb<zs[9]
    lo,hi=[(z-zs[8])/(zs[9]-zs[8]) for z in [za,zb]]
    c1=R('62.582621')
    assert 0<C0**2<C2<c1**2 and C0>62
    def coeff(name):
        return [sum(r*R(grid[name][34+i][16+j]) for i,r in enumerate(axis)) for j in range(3)]
    U,H=coeff('U'),coeff('H')
    out=[]
    for c in (C0,c1):
        d=B*T/(c*hg)
        assert 0<d<1
        def value(t):
            return sum(r*((1-d)*a+d*b) for r,a,b in zip(weights(t),U,H))
        a,b=value(lo),value(hi)
        out.extend([a,b,2*value((lo+hi)/2)-(a+b)/2])
    return min(out)+2/x-v2
def initial(name,knots,T,grid,depth=None):
    assert name in TESTS
    p0,drop,goal=TESTS[name]
    x,p,_,w,_=knots[0]
    assert x==R('.99999999') and p==R(p0) and R('.54')<w<R('.55')
    assert 1<T<R('1.14') and NF+B*T/C0<R('1.04') and NF>=1
    # The first incoming comparison excludes either start.
    L=R('1.000003')
    assert L>x and B<2
    assert 2*(L-x)*(2+R('.001')+1/(L*x))<R('.00002')<R('.0088')<p*p
    excess=grid_bound(grid,x,p,w,T)
    assert excess>(drop if depth is None else depth)
    x,p,_,w,_=knots[-1]
    assert x==1 and p>0
    E=(p*p+w*w-2)*MU/RS
    assert E>R(goal,10**9)**2
    return excess,isqrt(int(E*10**24))
def check(name,data,grid,depth=None):
    assert set(data)=={'duration','knots'} and len(data['knots'])==4097
    assert isinstance(data['duration'],str) and all(len(row)==5 and all(isinstance(z,str) for z in row) for row in data['knots'])
    T=R(data['duration']); k=[list(map(R,row)) for row in data['knots']]
    excess,end=initial(name,k,T,grid,depth)
    h=T/4096; mf=None
    for i,(a,d) in enumerate(zip(k,k[1:])):
        x,p,dp,w,dw=hermite(a,d,h)
        assert (x-RE/RS).lower()>0 and w.lower()>0
        assert ((1-x) if i<4095 else p).lower()>0
        m=P([NF+B*(T-i*h)/C0,-B*h/C0])
        x2=x*x
        r=x2*dp-x*w*w+1
        q=x2*dw+x*p*w
        f=x2*x2*(B*B)-m*m*(r*r+q*q)
        lo=f.lower()
        assert lo>0,(name,i,lo)
        if mf is None or lo<mf:mf=lo
    return dict(name=name,pieces=4096,exit_floor_nm_s=end,entry_excess_floor_1e9=int(excess*10**9),thrust_min_floor_1e24=mf)
if __name__=='__main__':
    grid=griddata()
    for name in TESTS:
        print(json.dumps(check(name,json.loads(Path(name+'.json').read_text()),grid)),flush=True)

