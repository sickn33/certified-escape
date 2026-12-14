from sections import *
from replay import wire
import subprocess,sys,os
def sha(data):return hashlib.sha256(data).hexdigest()
def edges():
    lines=[]
    def up(q):
        v=float(q)
        if Q(v)<q:v=math.nextafter(v,math.inf)
        assert Q(v)>=q
        return v
    for kind,layer,a,b,v,dr,du in sections():
        lines.append(' '.join(map(str,[kind,-up(-a),up(b),up(v),up(dr),up(du)])))
    return str(len(lines))+'\n'+'\n'.join(lines)+'\n'
def const():return ' '.join(wire().split()[3:7])+'\n'+config()
def run(path,mode,*args,extra='',expected=0):
    p=subprocess.run(['./deadline',str(path),mode,*map(str,args)],input=const()+extra,capture_output=True,text=True)
    if p.returncode!=expected:raise RuntimeError(str((mode,p.returncode,p.stdout[-300:],p.stderr[-300:])))
    return p.stdout.split()
def init(name):
    import numpy as np
    # General first layer plus diagonal second layer and an affine skip. Readout initially zero.
    R=np.random.default_rng(319)
    w=R.normal(size=(8,4))*[1.2,1.3,.18,.65]
    weights=np.r_[w.flatten(),R.uniform(-.45,.45,8),np.ones(8),np.zeros(8+8+4+1)]
    assert len(weights)==69
    np.savetxt(name,weights[None],fmt='%.17g')
def speed(e,scale):
    return math.isqrt(int(Q(float(e))*MU/RSOI*10**6*scale**2))
def term(path):
    curve=[]
    for i in [25]:
        line=run(path,'terminal',i)
        assert line[:3]==['TERMINAL',str(i),'25'] and int(line[3])>=8
        lo,hi=map(float,line[4:])
        assert 0<lo<=hi
        mm=max(speed(hi,1000),math.isqrt(int(settings(target())["threshold"]*MU/RSOI*10**12)))+1
        curve.append([target(),mm,int(line[3]),lo,hi])
    assert all(a[1]<=b[1] for a,b in zip(curve,curve[1:]))
    return curve
def evaluate(tag,start=0,end=64):
    path=Path(tag+'.net')
    h=sha(path.read_bytes())
    vals=list(map(float,path.read_text().split()))
    assert len(vals)==69 and all(math.isfinite(x) and abs(x)<=100 for x in vals)
    if tag=='d00':assert not any(vals[56:])
    a=run(path,'edges',extra=edges())
    assert a[0]=='EDGES' and int(a[1])>=COUNT and float(a[2])>0
    q=run(path,'hjb',start,end)
    assert q[:3]==['HJB4',str(start),str(end)] and int(q[3])>=end-start and Q(float(q[4]))<Q(-1,1000) and all(float(v)>0 for v in q[5:7])
    out=dict(tag=tag,sha256=h,inflow_boxes=int(a[1]),inflow_margin=float(a[2]),hjb_boxes=int(q[3]),rate_hi=float(q[4]),dq_lo=float(q[5]),B_lo=float(q[6]))
    if (start,end)==(0,64):
        out['trace']=term(path)
        out['terminal_boxes']=sum(row[2] for row in out['trace'])
        assert sha(path.read_bytes())==h
        Path('results/'+tag+'.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        print([row[:2] for row in out['trace'][::5]])
    return out
if __name__=='__main__':
    for t in sys.argv[1:]:
        data=evaluate(t)
        print({k:v for k,v in data.items() if k!='trace'})
