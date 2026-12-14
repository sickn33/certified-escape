"""Refine the two equality constraints, then export exact decimal Hermite knots."""
from rational import certify
from scipy.integrate import solve_ivp
from scipy.special import comb
from scipy.optimize import root
import numpy as np,json,sys,math,os
from pathlib import Path
R=6578.137*140.56362666731277
V=(398600.44/R)**.5
c=41.0898635/V
nf=1.0000001
def refine(target,q,N=512,loss=2e-6):
    T=target/100
    b=.001888*R**2/(2028*398600.44)*(1-loss)
    def advance(vec,dense=False):
        w,d=vec
        y=[.99999999,0,w]
        records=[]
        for k,tend in enumerate((d,T)):
            a=q[2+6*k:8+6*k]
            def rhs(t,state):
                z=t/tend
                v=1-z
                angle=a[0]*v**5+5*a[1]*z*v**4+10*a[2]*z*z*v**3+10*a[3]*z**3*v*v+5*a[4]*z**4*v+a[5]*z**5
                mag=b/(nf+b*(tend-t+(T if k==0 else 0))/c)
                x,p,w=state
                return [p,w*w/x-1/x**2-mag*math.cos(angle),-p*w/x+mag*math.sin(angle)]
            sol=solve_ivp(rhs,[0,tend],y,method='DOP853',rtol=3e-14,atol=2e-16,max_step=tend/70,dense_output=dense)
            assert sol.success
            y=list(sol.y[:,-1])
            if not k:turn=y[1]
            if dense:
                knots=[]
                for t in np.linspace(0,tend,N+1):
                    x,p,w=sol.sol(t);dp,dw=rhs(t,[x,p,w])[1:]
                    knots.append([repr(float(a)) for a in [x,p,dp,w,dw]])
                records.append(dict(duration=repr(float(tend)),knots=knots))
        if not dense:return np.array([turn,y[0]-1])
        assert abs(turn)+abs(y[0]-1)<5e-14
        left=records[0]['knots'][-1];right=records[1]['knots'][0]
        left[1]=right[1]='0'
        right[0]=left[0];right[3]=left[3]
        records[-1]['knots'][-1][0]='1'
        return dict(target=target,segments=records)
    val=root(advance,q[:2],tol=1e-12)
    return advance(val.x,True)
def work(target):
    rows=[json.loads(line) for line in Path('results/trials.jsonl').read_text().splitlines()]
    seed=max([r for r in rows if r['target']==target and r['success']],key=lambda v:v['speed'])
    last=''
    for N,loss in [(384,2e-6),(768,6e-6),(512,2e-5)]:
        try:
            data=refine(target,seed['params'],N,loss)
            stats=certify(data)
            Path('results/arc%02d.json'%target).write_text(json.dumps(data)+'\n')
            return stats
        except AssertionError as e:last=repr(e)
    raise RuntimeError((target,last))
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    numbers=list(map(int,sys.argv[1:]))
    with ProcessPoolExecutor(max_workers=min(8,len(os.sched_getaffinity(0))) if hasattr(os,'sched_getaffinity') else 1) as pool:
        for record in pool.map(work,numbers):print(json.dumps(record),flush=True)
