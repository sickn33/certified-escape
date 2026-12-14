"""Untrusted initial guesses. Run from a fresh copy of the four/ directory."""
from pathlib import Path
import numpy as np,sys,json
sys.path[:0]=[str(Path('improved').resolve()),str(Path('.').resolve())]
from sections import Q,MU,RSOI,settings,slabs
assert not Path('polished.json').exists()
Path('polished.json').write_bytes(Path('improved/second.json').read_bytes())
data=[]
b=.001888*float(RSOI)**2/(2028*float(MU))
gamma=b/62.582621
for index,h in enumerate((5,8,10,12)):
    m=settings(h)
    flight=json.loads(Path('path/results/arc%02d.json'%h).read_text())
    x,p,dp,w,dw=np.asarray(flight['segments'][1]['knots'],float).T
    r=(1-x[0]**2)/(2*float(m['L']))
    theta=np.arctan2(dp-w*w/x+1/x**2,dw+p*w/x)
    z=np.linspace(0,1,len(theta))
    co=np.polynomial.polynomial.polyfit(z,theta,7)
    a=slabs(h);assert len(a)==256
    for j in range(256):
        lo,hi,f,g,k=map(float,a[j])
        dn=gamma*h/100
        u=dn/(.05+dn)/float(m['S'])
        data.append([h/100,float(m['L']),f+k*u,g,r,*co])
    print(h,round(256*r,6),np.abs(np.polynomial.polynomial.polyval(z,co)-theta).max(),flush=True)
np.savetxt('seeds.txt',data,fmt='%.17g')
Path('polished.json').unlink()
