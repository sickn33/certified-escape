from seek import *
from scipy.interpolate import CubicSpline
from pathlib import Path
if Path('starts.csv').exists():
    arr=np.loadtxt('starts.csv').reshape(len(route),len(masses),4)
    for k,row in enumerate(arr):
        ok=np.isfinite(row[:,2])
        if ok.sum()>=4 and ok.sum()<len(row):
            row[~ok,2:]=CubicSpline(masses[ok],row[ok,2:])(masses[~ok])
    startinterp=CubicSpline(masses,arr[:,:,2:],axis=1)
def simul(grid,first=2842,reset=True,margin=0.,full=True,dt=3):
    grid=np.array(grid)
    d=np.diff(grid,axis=1)
    n=1+grid;active=route[route.index(first):]
    e0=startinterp(grid)
    y=e0[route.index(first),:,:,0].copy()
    speed=b/n
    worst=np.full(n.shape,4.)
    for index,(left,right) in enumerate(zip(active,active[1:]),start=route.index(first)):
        times=np.linspace(time[left],time[right],int((right-left)/dt)+1)
        if reset:
            y=np.maximum(y,e0[index,:,:,0])
        else:y[:,0]=np.maximum(y[:,0],e0[index,:,0,0])
        if full:y[:,-1]=np.maximum(y[:,-1],e0[index,:,-1,1])
        else:
            c0=grid[:,-1]+b*((time[right]-time[left])/.85)/c
            y[:,-1]=np.maximum(y[:,-1],startinterp(c0)[index,:,0])
        def rhs(row,a):
            r1,r2,r3,r4=row
            cyc=a+r4
            cross=r3+r2*cyc
            temp=speed-np.abs(cross)
            np.minimum(worst,temp,out=worst)
            ss=2*np.sqrt(np.maximum(0,(speed+cross)*(speed-cross)))+margin
            ss[:,:-1]+=np.diff(a,axis=1)/d*(b/c)/np.sqrt(cyc[:,:-1])
            return ss*r1
        H=fit(times)
        half=fit((times[:-1]+times[1:])/2)
        for t,h in enumerate(np.diff(times)):
            r1=h*rhs(H[t],y)
            r2=h*rhs(half[t],y+.5*r1)
            r3=h*rhs(half[t],y+.5*r2)
            r4=h*rhs(H[t+1],y+r3)
            y+=(r1+2*r2+2*r3+r4)/6
    return V*np.sqrt(y[:,0]),worst
def test(first=2842):
    vals=np.array([0.0006,.002,.004,.006,.008,.010,.012,.014,.017,.02,.025,.03,.035,.04,.05,.06,.075,.09,.11,.13,.15,.18,.21,.23])
    grid=np.array([[0,a,a+d] for a in vals for d in vals if a+d<=.231])
    score,r=simul(grid,first=first,dt=4)
    for q in vals[::2]:
        ii=np.flatnonzero(grid[:,1]==q)
        if len(ii)==0:continue
        i=ii[score[ii].argmin()]
        print('min',grid[i,1:],round(score[i],5),r[i].round(5))
    i=score.argmin();print('minimum',grid[i],score[i],r[i])
if __name__=='__main__':test(int(sys.argv[1]))
