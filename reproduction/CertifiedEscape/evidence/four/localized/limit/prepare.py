"""Untrusted initial guesses. Run from a fresh copy of the four/ directory."""
from pathlib import Path
import numpy as np,sys,json
import tempfile,os
root=Path('.').resolve()
sys.path[:0]=[str(root/'localized'),str(root/'improved'),str(root)]
out=root/'seeds.txt'
assert not out.exists()
from sections import Q,MU,RSOI,settings,slabs,adjoints
work=tempfile.TemporaryDirectory()
os.chdir(work.name)
for f in ("best.json","past.json"):Path(f).write_bytes((root/f).read_bytes())
Path('polished.json').write_bytes((root/'improved/second.json').read_bytes())
data=[]
b=.001888*float(RSOI)**2/(2028*float(MU))
gamma=b/62.582621
for index,h in enumerate((5,8,10,12)):
    Path('accepted.json').write_bytes((root/'localized'/('accepted%02d.json'%h)).read_bytes())
    Path('horizon').write_text('%02d\n'%h)
    adjoints.cache_clear()
    m=settings(h)
    flight=json.loads((root/('path/results/arc%02d.json'%h)).read_text())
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
np.savetxt(out,data,fmt='%.17g')
os.chdir(root)
work.cleanup()
