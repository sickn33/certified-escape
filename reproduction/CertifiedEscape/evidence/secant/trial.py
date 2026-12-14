from probe import *
from fractions import Fraction
from scipy.interpolate import BPoly
synth=json.load(open('../masswall/synthetic.json'))
X=BPoly.from_derivatives(time,np.column_stack([x,p,f]))
W=BPoly.from_derivatives(time,np.column_stack([w,g]))
DX=X.derivative();DDX=DX.derivative();DW=W.derivative()
def runner2(w0,T,loss,dense=False,fac=.999993):
    av=fac*b/1.1;k=loss*b/(2*c)
    def ode(t,y):
        x1,u,v,P,Q,S=y
        avd=k/(u*u+v*v)
        r=np.sqrt(Q*Q+S*S)
        return [u,v*v/x1-1/x1**2-av*(Q/r if r>0 else 1)-avd*u, -u*v/x1-av*(S/r if r>0 else 0)-avd*v,
              Q*(v*v-2/x1)/(x1*x1)-S*u*v/(x1*x1), -P+S*v/x1,(S*u-2*Q*v)/x1]
    result=solve_ivp(ode,[0,T],[x[0],0,w0,-1.,0.,0.],method='DOP853',dense_output=dense,rtol=2.e-13 if dense else 5.e-11,atol=2.e-15 if dense else 1.e-12)
    if dense:return result.sol
    assert result.success
    return result.y[:3,-1]
def wet(k,loss,fac=.999993,dense=False):
    st=next(q for q in synth['stages'] if q['k']==k)
    seed=[float(st['high']['knots'][0][3]),float(st['high']['duration'])]
    def shoot(seed):
        if dense:
            x1,u1,v1=runner2(*seed,loss,True,fac)(seed[1])[:3]
        else:
            x1,u1,v1=runner2(*seed,loss,False,fac)
        return [x1-x[k],(u1*w[k]-v1*p[k])/v[k]]
    sol=root(shoot,seed,tol=1.e-12)
    assert np.linalg.norm(sol.fun)<2.e-10
    q=runner2(*sol.x,loss,True,fac)
    rho=np.linalg.norm(q(sol.x[1])[1:3])/v[k]
    return sol.x[1],q,rho

def run(loss,fac=.999993):
   k0=2842
   dd=np.array([coef(x[i],z[i]) for i in range(k0,len(x))])
   from scipy.interpolate import CubicSpline
   L=CubicSpline(time[k0:],dd)
   def step(t,y):
      xx=X(t);pp=DX(t);ff=DDX(t);ww=W(t);gg=DW(t)
      v2=pp*pp+ww*ww
      scale=y*y
      per=scale*(ww*ff-pp*gg-ww*v2/xx)+ww/xx**2
      acc=fac*np.array([b,b/1.1])
      along=np.sqrt(acc*acc*v2-per*per)
      along[1]-=b*loss/(2*c*y[1])
      along[0]+=b/(2*c*y[0])*(30*(scale[1]-scale[0])*v2-2*L(t))
      return (along-pp/xx**2-scale*(pp*ff+ww*gg))/(v2*y)
   r=float(synth['stages'][0]['scales'][0][0])
   for st in synth['stages']:
      k=st['k'];m=k+len(st['scales'])-1
      _,_,w0=wet(k,loss,fac)
      res=solve_ivp(step,[time[k],time[m]],[r,w0],max_step=(time[m]-time[k])/10,method='DOP853',rtol=5.e-11,atol=1.e-13)
      assert res.success
      r=res.y[0,-1]
   print(loss,V*np.sqrt(r*r*v[-1]**2-2),flush=True)
if __name__=='__main__':
    import sys
    for zeta in map(float,sys.argv[1:]):run(zeta)
