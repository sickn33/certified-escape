"""Lower bounds on the best possible output of the four-dimensional graph test.
Only run with the strengthened inlet and the four specified coordinate boxes.
These probes may start outside the reachable set. They are NOT physical witnesses.
"""
from pathlib import Path
import sys,json,copy
from fractions import Fraction as Q
from math import isqrt
sys.path.insert(0,str(Path('path').resolve()))
import power as P
from sections import settings,slabs,target,RSOI,MU
if not __debug__:raise RuntimeError('Assertions required')
def certify(data,h,mode):
    assert set(data)=={'hundredths','mode','slab','knots'}
    assert h in (5,8,10,12) and data['hundredths']==h
    assert data['mode']==mode and mode in (0,1)
    cfg=settings(h)
    T,L,M,S,H,Dt=(cfg[k] for k in ('T','L','M','S','hh','D'))
    B=Q(1888,10**6)*RSOI**2/(2028*MU)
    c2=Q('41.0898635')**2*RSOI/MU
    gamma=B/Q('62.582621')
    assert Q('62.58262')**2<c2<Q('62.582621')**2 and 0<20*T*gamma<H
    assert H==16*T/25 and S==H/(1+H) and Dt>=0 and T==Q(h,100)
    assert B==P.B and RSOI==P.RS and P.MU==MU
    # The inlet is required for every u, not just for launchable states.
    N=96
    assert len(data['knots'])==N+1
    assert all(len(k)==5 and all(type(x)==str for x in k) for k in data['knots'])
    knots=[list(map(Q,k)) for k in data['knots']]
    x,p,_,w,_=knots[0]
    assert p==0 and 0<x<1 and w>0
    j=data['slab'];assert type(j)==int and 0<=j<256
    lo,hi,c,a,d=slabs(h)[j]
    r=(1-x*x)/(2*L)
    u=20*gamma*T/((1+20*gamma*T)*S)
    assert lo<r<hi and 0<u<1
    gap=c+a*r+d*u-w*w+2/x
    assert gap>0
    amax=min(2*L/T**2,M/T)
    eps=mode*Q('0.00049999')
    assert 0<=2*eps<=Q(mode,1000)
    smallest=[None]*5;where=[-1]*5
    def positive(test,idx,k):
        lo=test.lower()
        assert lo>0,('nonpositive Bernstein control',idx,k,lo)
        if smallest[idx] is None or lo<smallest[idx]:
            smallest[idx]=lo;where[idx]=k
    dt=T/N
    for i,(l,k) in enumerate(zip(knots,knots[1:])):
        X,U,A,W,Z=P.hermite(l,k,dt)
        positive(X-cfg['a'],0,i);positive(W,1,i)
        rate=U*U+X*A
        positive(rate,2,i);positive(amax-rate,3,i)
        n=P.P([1+gamma*(T-i*dt),-gamma*dt])
        radial=X*X*A-X*W*W+1
        tr=X*X*(Z-eps)+X*U*W
        disk=X*X*X*X*(c2*gamma**2)-n*n*(radial*radial+tr*tr)
        positive(disk,4,i)
    x,p,_,w,_=knots[-1]
    assert x==1 and p>0
    energy=p*p+w*w-2
    assert energy>cfg['threshold']
    endpoint=isqrt(int(energy*MU/RSOI*10**24))
    return dict(h=h,mode=mode,slab=j,rate_margin=mode,trace_floor_nm_s=endpoint,strict_inlet_slack_1e15=int(10**15*gap),min_1e24=smallest,index=where)
def tests(h):
    rows=[]
    for mode in (0,1):
        a=json.loads(Path('limit/%02d-%d.json'%(h,mode)).read_text())
        result=certify(a,h,mode)
        from limit.alternate import replay
        assert result['trace_floor_nm_s']==replay(a,h,mode)
        rows.append(result)
        for word,mutate in [('time',lambda d:d.update(hundredths=h+1)),('slab',lambda d:d.update(slab=0)),
              ('inlet',lambda d:d['knots'][0].__setitem__(3,'2.1')),
              ('force',lambda d:d['knots'][1].__setitem__(4,'3.0')),
              ('rate',lambda d:d['knots'][0].__setitem__(2,'-0.1'))]:
            bad=copy.deepcopy(a);mutate(bad)
            try:certify(bad,h,mode)
            except AssertionError:continue
            raise RuntimeError('accepted invalid probe '+word)
    assert rows[0]['trace_floor_nm_s']<rows[1]['trace_floor_nm_s']
    print('TIMED_TRACE_FLOORS',h,*(row['trace_floor_nm_s'] for row in rows),'REJECTED',10,flush=True)
    return rows
if __name__=='__main__':
    data=[tests(h) for h in (5,8,10,12)]
    Path('probe-results.json').write_text(json.dumps(data,sort_keys=True,indent=2)+'\n')
