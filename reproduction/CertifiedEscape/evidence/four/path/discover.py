"""Numerical search only. The rational verifier consumes knots, never these integration logs."""
from ctypes import CDLL,c_int,c_double,POINTER
import json,sys,math,os
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
lib=CDLL('./fly.so')
dp=POINTER(c_double)
lib.run.argtypes=[dp,dp,c_int]+[c_double]*4
lib.run.restype=c_int
R=6578.137*140.56362666731277
V=(398600.44/R)**.5
b=.001888*R**2/(2028*398600.44)*(1-2e-6)
c=41.0898635/V
nf=1.0000001
def fly(a,T,N=136):
    a=np.require(a,dtype='float64',requirements=['C','A'])
    assert len(a)==14 and N%8==0
    q=np.zeros(25)
    r=lib.run(a.ctypes.data_as(dp),q.ctypes.data_as(dp),N,T,b,c,nf)
    if r:q[0]=10;q[2]=10;q[5]=-1e5;q[22]=-1
    return q
def opt(item):
    j,target=item
    T=target/100
    def objective(a):return -fly(a,T)[5]
    def equality(a):
        q=fly(a,T)
        return np.array([q[0],q[2]-1])
    def inequality(a):
        q=fly(a,T)
        return np.r_[-q[6:13],q[14:22],q[22]-.16,q[3]-.01,q[24]-.01,b*math.cos(a[2])/(nf+b*(a[1]+T)/c)+1-a[0]**2-.05]
    start=[
        [1.50-1.6*T,.12+2*T,0,.4,.7,1.,1.4,1.7,1.5,1.7,1.9,2,2.1,2.2],
        [1.43-1.3*T,.24+1.6*T,0,.2,.4,.7,1.,1.2,1.4,1.6,1.8,2.,2.2,2.4],
        [1.22-1.8*T,.4+1.45*T,0,.07,.15,.3,.7,1.1,1.3,1.5,1.7,2.,2.3,2.7],
        [1.49-.55*T,.22+.8*T,0,.2,.45,.6,.8,1.,.75,1,1.2,1.5,1.75,2],
        [.76,.63,0,.02,.1,.25,.5,.75,.9,1,1.4,1.7,2.,2.4]
    ][j]
    bounds=[(.501,1.696),(.01,.966)]+[(-1,4.0)]*12
    res=minimize(objective,start,method='SLSQP',constraints=[dict(type='eq',fun=equality),dict(type='ineq',fun=inequality)],bounds=bounds,options={'maxiter':250,'ftol':5e-12,'eps':1e-7})
    q=fly(res.x,T,N=400)
    good=abs(q[0])+abs(q[2]-1)<2e-5 and q[5]>0 and q[22]>.1 and q[23]<1.000000001 and q[24]>.0001
    return dict(j=j,target=target,iterations=res.nit,speed=1000*V*math.sqrt(max(0,q[5])),params=res.x.tolist(),results=q.tolist(),success=bool(good))
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor,as_completed
    horizon=[2,4,5,8,10,12,15,17,20,22,25]
    with ProcessPoolExecutor(max_workers=min(8,len(os.sched_getaffinity(0)))) as pool,open('trials.jsonl','w',buffering=1) as f:
        futures=[pool.submit(opt,(j,k)) for j in range(5) for k in horizon]
        for task in as_completed(futures):
            data=task.result()
            print(json.dumps(data),file=f)
    results=[json.loads(line) for line in Path('trials.jsonl').read_text().splitlines()]
    for k in horizon:
        ok=[r for r in results if r['target']==k and r['success']]
        if not ok:print(k,'NO');continue
        y=max(ok,key=lambda v:v['speed'])
        print(k,y['j'],round(y['speed'],5),np.round(y['params'][:2],4),np.round(y['results'][:5],4),flush=True)
