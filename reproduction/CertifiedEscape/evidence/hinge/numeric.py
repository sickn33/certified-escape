"""Exploratory semidiscrete characteristics. No results here are certified."""
import numpy as np, json
from pathlib import Path
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp
data=json.loads(Path('improved.json').read_text())
x,p,f,w,g=np.array(data['knots'],float).T; N=len(x)-1
time=np.linspace(0,float(data["duration"]),N+1)
R=6578.137*140.56362666731277;mu=398600.44;V=np.sqrt(mu/R)*1e3
b=.001888*R**2/(2028*mu);c=41.0898635*1e3/V
v=np.hypot(p,w);z=p/v;E=v*v-2/x
P=(w/v)**2
D=(p*f+w*g)/v
F=((f-z*D)/(v*v)-P/x)/np.sqrt(P)
K=np.sqrt(P)/x**2
at=D+z/x**2
ah=K+F*v*v
h=.1
fit=CubicSpline(time,np.column_stack([v,F,K,2/x]))
def arc(low,hi,first=0,last=N,mark=False):
    dt=time[first:last+1]
    def field(t,y):
        v,F,K,r=fit(t)
        A=K+F*(y+r); B=np.array([b,b/(1+h)])
        along=np.sqrt(np.maximum(0,(B-A)*(B+A)))
        along[0]+=(y[1]-y[0])*b/(2*h*c*np.sqrt(max(.05,y[0]+r)))
        return 2*along*v
    y=solve_ivp(field,[dt[0],dt[-1]],np.array([low,hi]),t_eval=dt,method="DOP853",rtol=5.e-10,atol=5.e-11).y
    v,F,K,r=fit(dt).T
    A=K+F*(y+r); B=np.array([b,b/(1+h)])[:,None]
    return y, B-abs(A)
if __name__=="__main__":
 print('endpoint',x[0],w[0],f[0],at[0],ah[0],V*np.sqrt(E[-1]),'amin',at.min(),at.argmax(),time[-1])
 k=np.arange(0,len(x),300)
 print(np.round(np.array([k,E[k],F[k],K[k],at[k],ah[k]]).T,5))
 for p0 in [.519,.526,.532,.54]:
    for q0 in [.49,.50,.51,.52]:
        y,s=arc(p0*p0-2/x[0],q0*q0-2/x[0])
        print(p0,q0,np.round(s.min(axis=1),8),s.argmin(axis=1),V*np.sqrt(max(y[0,-1],0)),y[1,-1])
