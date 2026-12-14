"""Produce rational knot proposals from the GPU search. Numerical only."""
from pathlib import Path
import numpy as np,json
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
D=6578.137*140.56362666731277
b=.001888*D**2/(2028*398600.44)
def design(initial,inputs,N=96):
    estimate,r,alpha,beta,j,rate=initial
    T,L,C,R,_,*co=inputs
    x0=np.sqrt(1-2*L*r)
    w0=np.sqrt(C+R*r+2/x0-4.e-8)
    def rhs(t,state):
        x,p,w=state
        q=t/T;angle=np.polynomial.polynomial.polyval(q,co)+a*(1-q)+beta
        avail=b*(1-2.e-6)/(1+b*(T-t)/62.582621)
        return [p,(w*w-1/x)/x+avail*np.sin(angle),-p*w/x+avail*np.cos(angle)+rate]
    def trial(value,out=False):
        nonlocal a
        a=value
        sol=solve_ivp(rhs,[0,T],[x0,0.,w0],method='DOP853',rtol=4e-14,atol=1.e-16,max_step=T/24,dense_output=out)
        assert sol.success
        return sol if out else sol.y[0,-1]-1
    a=alpha
    best=brentq(trial,alpha-.001,alpha+.001,xtol=1e-14)
    sol=trial(best,True)
    knots=[]
    for t in np.linspace(0,T,N+1):
        x,p,w=sol.sol(t)
        _,g,v=rhs(t,[x,p,w])
        knots.append(list(map(str,(x,p,g,w,v))))
    assert abs(x-1)<2e-14
    knots[-1][0]='1'
    speed=np.sqrt((p*p+w*w-2)*398600.44/D)*1000
    assert abs(speed-estimate)<.0002
    return dict(hundredths=round(T*100),mode=int(rate>0),slab=int(j),knots=knots)
if __name__=='__main__':
    data=np.loadtxt('seeds.txt').reshape(4,256,13)
    for name,rows in json.load(open('proposals.json')).items():
        h=int(name[:2]);j=int(rows[0][4])
        value=design(rows[0],data[[5,8,10,12].index(h),j])
        Path(name+'.json').write_text(json.dumps(value,separators=(',',':'))+'\n')
        print('PROPOSED',name,j)
