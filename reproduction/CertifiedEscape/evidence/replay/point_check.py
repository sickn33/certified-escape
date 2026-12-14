"""Independent spot checks of the unguarded HJB formula in the original velocity coordinates.

This does not check coverage. MPFR with interval subdivision remains the differential verifier.
Use the case directory with the original dual executable, data and grid wire format.
"""
from pathlib import Path
import math,os,subprocess,sys,json,tempfile
from fractions import Fraction as Q
from flint import arb as A,arb_series as L,ctx
if not __debug__:raise RuntimeError('Assertions required')
ctx.prec=168
def fix(v):
    r=Q(v)
    return A(r.numerator)/r.denominator
def series(a,da):
    return L([a,da],2)
def sigma(q):
    return 1-2/(1+(2*q).exp())
def interpolate(x):
    return [(1-x)*(1-2*x),4*x*(1-x),x*(2*x-1)]
def net(weights,values):
    a=weights
    h=[sigma(sum(a[3*i+k]*v for k,v in enumerate(values))+a[36+i]) for i in range(12)]
    j=[sigma(sum(a[48+12*i+k]*v for k,v in enumerate(h))+a[192+i]) for i in range(12)]
    return a[216]+sum(a[204+k]*v for k,v in enumerate(j))
R=fix('6578.137')*fix('140.56362666731277')
mu=fix('398600.44')
b=fix('0.001888')*R**2/(2028*mu)
c=fix('41.0898635')*(R/mu).sqrt()
def residual(g,weights,point):
    i,j,m,tx,tz,aux=point
    # Match the exact input coordinate after the C++ driver changes local basis.
    tx=(Q(float(2*tx-1))+1)/2
    tz=(Q(float(2*tz-1))+1)/2
    span=Q(g['span'])
    assert span==Q(0.1)
    left=Q(g['x'][i]);dx=Q(g['x'][i+1])-left
    bot=Q(g['z'][j]);dz=Q(g['z'][j+1])-bot
    x=fix(left+dx*tx);z=fix(bot+dz*tz)
    a=Q(aux)
    d=a if m<2 else Q(1)
    rho=fix(1/(1+span*a) if m<2 else a/(1+span))
    def partial(k):
        xx=series(x,int(k==0));zz=series(z,int(k==1))
        dd=series(fix(d),fix(1/span) if m<2 and k==2 else 0)
        inv=series(rho,-rho*rho if k==2 else 0)
        s=(1-inv)/(1-fix('0.95')*inv)
        X=interpolate((xx-fix(left))/fix(dx))
        Z=interpolate((zz-fix(bot))/fix(dz))
        def val(key):
            t=g[key]
            return sum(X[kx]*Z[kz]*A(t[2*i+kx][2*j+kz]) for kx in range(3) for kz in range(3))
        return (1-dd)*val('U')+dd*val('H')+net(weights,[xx,zz,s])
    fx,fz,fn=map(partial,range(3))
    assert fx[0].overlaps(fz[0]) and fx[0].overlaps(fn[0])
    Y=fx[0]+2/x
    assert Y>0
    v=Y.sqrt()
    p=z*v
    w=(fix(1-(bot+tz*dz)**2)*Y).sqrt()
    # Chain rule for e(x,p,w)-F(x,p/sqrt(p^2+w^2),n).
    px=2/(x*x)-fx[1]
    pp=2*p-fz[1]*w*w/v**3
    pw=2*w+fz[1]*p*w/v**3
    free=px*p+pp*(w*w/x-1/(x*x))-pw*p*w/x
    powered=b*(rho*(pp*pp+pw*pw).sqrt()+fn[1]/c)
    answer=(free+(powered if m in (1,2) else 0))/v
    assert answer.is_finite() and answer.rad()<fix('1e-28')
    return answer
def probes():
    for i in range(18):
        for j in range(20):
            k=20*i+j
            for m in range(4):
                t=(k+3*m)%8
                a=[0.,1.,.5,.75,.25,.125,.625,.375][t]
                v=[1.,.5,0.,.375,.75,.125,.875,.625][(k//8+3*m)%8]
                d=[0.,1.,.875,.25,.5,.125,1.,0.][(k//16+5*m)%8]
                yield i,j,m,a,v,d
def intervals(tag,pts):
    with tempfile.TemporaryDirectory(prefix='contact-points-') as name:
        f=Path(name)/'probes'
        f.write_text(''.join(' '.join(map(str,row))+'\n' for row in pts))
        with open('grid.in') as stream:
            out=subprocess.run(['./dual','0','18',tag+'.net','1',str(f)],stdin=stream,text=True,
                capture_output=True,env=dict(os.environ,LOGCAP='1'))
    assert out.returncode==3 and out.stdout.splitlines()[-1]==f'PROBES {len(pts)}'
    parsed=[row.split() for row in out.stdout.splitlines() if row.startswith('STATE ')]
    assert len(parsed)==len(pts)
    return parsed
def compare(ans,interval):
    kind,state,a,b=interval
    lo=float(a);hi=float(b)
    assert kind=='STATE' and math.isfinite(lo) and math.isfinite(hi) and lo<=hi
    assert ans>=A(lo) and ans<=A(hi),(ans,lo,hi)
def run(tag):
    model=[A(float(w)) for w in Path(tag+'.net').read_text().split()]
    assert len(model)==217 and all(p.is_exact() and p.is_finite() for p in model)
    grid=json.loads(Path('best.json').read_text())
    pts=list(probes())
    assert len(pts)==1440 and set(r[:3] for r in pts)=={(i,j,m) for i in range(18) for j in range(20) for m in range(4)}
    for side in range(3):
        assert {0.,1.}<={pt[3+side] for pt in pts}
    extra=Path(tag+'.outside')
    if extra.exists():
        a=extra.read_text().split()
        assert len(a)==6
        pts.append(tuple(map(int,a[:3]))+tuple(map(float,a[3:])))
    iv=intervals(tag,pts)
    answers=[residual(grid,model,row) for row in pts]
    for i,(val,interval) in enumerate(zip(answers,iv)):
        try:compare(val,interval)
        except AssertionError as e:raise AssertionError((i,pts[i],interval,val)) from e
    for m in range(4):
        k=max(range(m,1440,4),key=lambda j:float(abs(answers[j])))
        a=iv[k].copy()
        a[2],a[3]=[str(float(v)+1) for v in a[2:]]
        try:compare(answers[k],a)
        except AssertionError:continue
        raise AssertionError('Altered residual accepted')
    if tag in ('c18','c22'):
        assert len(pts)==1441 and iv[-1][1]=='1'
        assert answers[-1]>fix('0.69' if tag=='c18' else '0.66')
        print('UNRESTRICTED_POINT',tag,answers[-1])
    print('POINT_CROSSCHECK',tag,len(pts),4,flush=True)
if __name__=='__main__':run(sys.argv[1])
