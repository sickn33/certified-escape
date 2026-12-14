"""Numerical discovery for an exact entire interval of radial-rest times.
Run after four/path discovery. The proof uses the exported knots directly.
"""
from seed import refine,V
import numpy as np
from pathlib import Path
import json,gzip,sys
def params(t,anchors):
    X=np.array([5,8,10,12])
    return sum(np.array(anchors[str(j)])*np.prod([(t-k)/(j-k) for k in X if j!=k]) for j in X)
def path(m,N,loss,anchors):
    t=m/4
    s=refine(t,params(t,anchors),N,loss)['segments']
    assert abs(float(s[1]['duration'])-t/100)<1e-14
    s[1]['duration']=str(t/100)
    x,p,_,w,_=map(float,s[-1]['knots'][-1])
    v=1000*V*(p*p+w*w-2/x)**.5
    print(m,t,v,s[0]['duration'],s[0]['knots'][0][3],flush=True)
    return (m,s)
def run(N,loss,start,end):
    anchors=json.loads(Path('anchors.json').read_text())
    payload={m:s for m,s in [path(m,N,loss,anchors) for m in range(start,end+1)]}
    filename=Path('results')/('paths-%d-%d.json.gz'%(start,end))
    filename.write_bytes(gzip.compress((json.dumps(payload,separators=(',',':'))+'\n').encode(),compresslevel=6,mtime=0))
if __name__=='__main__':
    run(int(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]))
