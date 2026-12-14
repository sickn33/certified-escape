"""Propose curves for a bound on corrections that are concave in the compact mass.
No numerical output here can certify an inequality. Run both exact checkers.
"""
from trial import wet,synth,b,c,data,V,x,p,f,w,g,v,time,X,DX,DDX,W,DW,np,solve_ivp,Fraction,json
from pathlib import Path
H=float(.1)
loss=.9
alpha=.999996
def fmt(z):return f'{float(z):.18f}'
def high(k):
    T,sol,rho=wet(k,loss,fac=alpha,dense=True)
    t=np.linspace(0,T,1793)
    x1,u,v,P,Q,S=sol(t)
    mag=np.hypot(Q,S)
    mag[0]=1;Q[0]=1
    av=alpha*b/(1+H);pen=loss*b/(2*c*(u*u+v*v))
    f=v*v/x1-1/x1**2-av*Q/mag-pen*u
    g=-u*v/x1-av*S/mag-pen*v
    knots=[[fmt(q) for q in row] for row in np.array([x1,u,f,v,g]).T]
    knots[0][:2]=[data['knots'][0][0],'0']
    knots[-1][0]=data['knots'][k][0]
    for j in (1,3):knots[-1][j]=str(Fraction(fmt(rho))*Fraction(data['knots'][k][j]))
    return dict(duration=fmt(T),knots=knots),float(fmt(rho))
def step(t,y,vector=False):
    xx=X(t);pp=DX(t);ff=DDX(t);ww=W(t);gg=DW(t)
    v2=pp*pp+ww*ww
    scale=y*y
    per=scale*(ww*ff-pp*gg-ww*v2/xx)+ww/xx**2
    acc=alpha*np.array([b,b/(1+H)])
    if vector:acc=acc[:,None]
    along=np.sqrt(acc*acc*v2-per*per)
    xi=(t-time[2842])/(time[-1]-time[2842])
    along[1]-=b*loss/(2*c*y[1])
    along[0]+=b/(2*c*y[0])*((20+1/H)*(scale[1]-scale[0])*v2+20*H*(3.45+3.1*xi)-.067)
    return (along-pp/xx**2-scale*(pp*ff+ww*gg))/(v2*y)
def create(save):
    stages=[];r=float(synth['stages'][0]['scales'][0][0])
    for st in synth['stages']:
        k=st['k'];end=k+len(st['scales'])-1
        reset,q=high(k)
        tt=time[k:end+1]
        eq=solve_ivp(step,(tt[0],tt[-1]),[r,q],rtol=3e-13,atol=2e-15,method='DOP853',t_eval=tt,max_step=(tt[-1]-tt[0])/35)
        assert eq.success
        ds=step(tt,eq.y,True)
        knots=[[fmt(a),fmt(b1),fmt(c1),fmt(d1)] for a,b1,c1,d1 in zip(eq.y[0],ds[0],eq.y[1],ds[1])]
        assert eq.y[0,0]==r and eq.y[1,0]==q
        r=eq.y[0,-1]
        stages.append(dict(k=k,high=reset,scales=knots))
        print(k,end,eq.y[:,0],eq.y[:,-1],flush=True)
    energy=r*r*v[-1]**2-2
    print('sample',V*np.sqrt(energy),flush=True)
    obj=dict(launch=synth['launch'],stages=stages)
    Path(save).write_text(json.dumps(obj,separators=(',',':'))+'\n')
if __name__=="__main__":create('curved.json')
