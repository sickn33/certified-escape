from grid import *
import sys
def wire():
    p=HERE/'best.json'
    if hashlib.sha256(p.read_bytes()).hexdigest()!=DIGEST:raise RuntimeError('wrong grid')
    d=json.loads(p.read_bytes())
    b=Q('.001888')*RSOI**2/(2028*MU)
    c2=Q('41.0898635')**2*RSOI/MU
    l,h=float(b)*(1-1e-7),float(b)*(1+1e-7)
    a,z=math.sqrt(c2)*(1-1e-7),math.sqrt(c2)*(1+1e-7)
    assert Q(l)<b<Q(h) and Q(a)**2<c2<Q(z)**2
    return ' '.join(map(str,[18,20,d['span'],l,h,a,z,*d['x'],*d['z'],*[v for k in ['U','H'] for r in d[k] for v in r]]))
