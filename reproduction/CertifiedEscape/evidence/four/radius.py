"""Finite-horizon radial confinement. Exact rational bounds are independent of the trainer."""
from inlet import *
from inlet import energy as linear_history
from history import bound as curve
@lru_cache(None)
def energy(x):
    if x<Q(".945"):return linear_history(x)
    return min(curve(x),linear_history(x))
from grid import RSOI, R0, MU, DIGEST, bernstein_from_three
import json,hashlib
from pathlib import Path
assert __debug__
@lru_cache(None)
def universal():
    a=Path('best.json').read_bytes()
    assert hashlib.sha256(a).hexdigest()==DIGEST
    obj=json.loads(a)
    x=list(map(Q,obj["x"]));z=list(map(Q,obj["z"]))
    assert all(x[i]<x[i+1] for i in range(18)) and z[10]==0 and z[20]==1
    assert x[0]<Q('6378.137')/RSOI and x[-1]>1
    assert Q('.001888')*RSOI**2/(2028*MU)<2 and Q('41.0898635')**2*RSOI>Q('62.5')**2*MU
    # Cover all outward cells, including every interpolation in mass.
    vals=[]
    for layer in ('U','H'):
        a=[list(map(Q,v)) for v in obj[layer]]
        for i in range(18):
            for j in range(10,20):
                A=[bernstein_from_three(row[2*j:2*j+3]) for row in a[2*i:2*i+3]]
                vals.extend(v for row in zip(*A) for v in bernstein_from_three(row))
    assert len(vals)==3240
    return max(vals)
def down(v,d=10**8):return Q(math.isqrt(int(d*d*v)),d)
def ceil(v,d=10**8):return Q(math.ceil(v*d),d)
def table(target):
    assert isinstance(target,int) and 1<=target<=25
    T=Q(target,100)
    U=Q(71,10)
    assert universal()<U
    # Starting at or below 1/8 would require >1/4 unit at any speed compatible
    # with the reference certificate. Integrate dx/v with left endpoints.
    time=Q(0)
    for k in range(128,1024):
        time+=Q(1,1024)/root_up(U+Q(2048,k))
    assert time>T,(float(time),target)
    a=Q(1,8)
    steps=[]
    while True:
        # max_{a<=x<=1} 1/x+2x
        G=max(3,1/a+2*a)
        U0=min(U,ceil(energy(a)))
        K=root_up(U0+2/a)
        # 2 int_0^T (T-t) ( E_0+4 K t + 4t^2 + G ) dt
        C=min(U+G,U0+G+Q(4,3)*K*T+Q(2,3)*T*T)
        steps.append((a,U0,K,G,C))
        b=down(1-C*T*T)
        if b<=a:break
        assert b*b<=1-C*T*T and b<1
        a=b
        assert len(steps)<160
    E=ceil(U0+4*K*T+4*T*T)
    force=ceil(U0+G+2*K*T+Q(4,3)*T*T)
    return dict(a=a,E0=U0,K=K,C=C,force=force,E=E,T=T,steps=steps)
if __name__=='__main__':
    print('energy initial (all x)',float(universal()))
    for i in [2,4,5,8,10,12,15,17,20,22,25]:
        d=table(i)
        print(i, len(d['steps']), *(round(float(d[k]),6) for k in ['a','E0','K','C','force','E']), round(float(d['E']*MU/RSOI)**.5*1000,3))
