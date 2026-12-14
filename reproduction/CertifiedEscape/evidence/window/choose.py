"""Select the smallest polynomial degree meeting the proposed budget, then validate."""
from pathlib import Path
import math,sys,subprocess
import concurrent.futures as cf
import os,json
def label(j):
    assert 20<=j<48
    return 'p08' if j<32 else 'p10' if j<40 else 'p12'
def test(j,path,limit):
    vec=label(j)
    prefix=['./transport',vec+'.net',str(path),str(j),str(limit)]
    cert=[]
    for args in [['edges'],['hjb','0',str(j+1)]]:
        p=subprocess.run(prefix+args,text=True,input=Path(vec+'.in').read_text(),capture_output=True,timeout=4200)
        if p.returncode!=0:return None,str(p.returncode)+' '+p.stdout[-300:]+p.stderr[-200:]
        cert.extend(p.stdout.splitlines())
    assert len(cert)==3
    for line,kind in zip(cert,['ENTRANCE','EXIT','EXTEND']):
        val=line.split()
        assert val[:2]==[kind,str(j)] and len(val)==(6 if kind=='EXTEND' else 4)
        if kind=='EXTEND':assert val[2:4]==['0',str(j+1)]
        assert int(val[-2])>0 and math.isfinite(float(val[-1])) and float(val[-1])<0
    return cert,None
def attempt(j):
    rows=[s.split() for s in Path('learn.log').read_text().splitlines() if s.startswith('READY ')]
    failures=[]
    for line in sorted(rows,key=lambda s:int(s[1])):
        _,d,x,b,it=line
        if int(x)!=j or float(b)>limit*.001:continue
        path=Path(f'chosen/{j}.coef')
        path.write_text(d+'\n'+Path('candidate/%02d-%s.pol'%(j,d)).read_text())
        result,why=test(j,path,limit)
        if result is None:failures.append((d,why));continue
        return dict(j=j,degree=int(d),proof=result,tries=failures)
    return dict(j=j,degree=None,tries=failures)
if __name__=='__main__':
    limit=int(sys.argv[1]);jobs=int(sys.argv[2])
    Path('chosen').mkdir(exist_ok=True)
    subprocess.run(['sh','build.sh','transport'],check=True)
    with cf.ThreadPoolExecutor(jobs) as pool:
        for fut in cf.as_completed([pool.submit(attempt,j) for j in range(20,48)]):
            print(json.dumps(fut.result(),sort_keys=True),flush=True)
