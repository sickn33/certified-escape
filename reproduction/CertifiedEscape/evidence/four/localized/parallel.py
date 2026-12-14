"""Recompute the HJB check per disjoint root, then combine only a complete partition."""
from report import *
from concurrent.futures import ThreadPoolExecutor,as_completed
import time,platform
def assemble(tag,path):
    path=Path(path)
    rows=[json.loads(line) for line in path.read_text().splitlines()]
    assert len(rows)==66 and rows[-1]['finished']>rows[0]['time']
    for name,val in rows[0]['files'].items():assert val==sha(Path(name).read_bytes())
    assert set(rows[0]['files'])==set(required(tag))
    data=rows[1:-1]
    have=set();n=0;worst=-1e30;speed=1e30;Y=1e30
    for row in data:
        assert row[0]=='HJB4' and len(row)==7
        a,b,count=map(int,row[1:4])
        assert b==a+1 and a not in have and a in range(64) and count%2==1 and count>0
        have.add(a);n+=count
        assert Q(float(row[4]))<Q(-1,1000) and all(0<float(v)<math.inf for v in row[5:])
        worst=max(worst,float(row[4]));speed=min(speed,float(row[5]));Y=min(Y,float(row[6]))
    assert len(have)==64
    net=tag+'.net'
    e=run(net,'edges',extra=edges())
    assert e[0]=='EDGES' and int(e[1])>=256 and float(e[2])>0
    trace=term(net)
    d=dict(tag=tag,sha256=sha(Path(net).read_bytes()),inflow_boxes=int(e[1]),inflow_margin=float(e[2]),hjb_boxes=n,rate_hi=worst,dq_lo=speed,B_lo=Y,trace=trace,terminal_boxes=sum(r[2] for r in trace))
    print(tag,n,worst,[[row[0],row[1]] for row in trace[::5]],flush=True)
    return d
def required(tag):return 'build.sh mp.h deadline.cpp best.json grid.py replay.py inlet.py history.py past.json polished.json lift.py accepted.json deficit.py radius.py horizon sections.py report.py parallel.py'.split()+[tag+'.net']
def launch(tag):
    subprocess.run(['sh','build.sh','deadline'],check=True)
    net=tag+'.net'
    print('Edges',run(net,'edges',extra=edges()),flush=True)
    def task(i):return run(net,'hjb',i,i+1)
    info={name:sha(Path(name).read_bytes()) for name in required(tag)}
    workers=min(8,len(os.sched_getaffinity(0))) if hasattr(os,'sched_getaffinity') else 1
    log=Path('results/'+tag+'.roots')
    log.parent.mkdir(exist_ok=True)
    with log.open('w',buffering=1) as out:
        print(json.dumps(dict(files=info,workers=workers,time=time.time(),platform=platform.platform())),file=out)
        with ThreadPoolExecutor(workers) as pool:
            jobs=[pool.submit(task,i) for i in range(64)]
            for f in as_completed(jobs):
                if f.cancelled():continue
                try:line=f.result()
                except Exception as e:
                    for j in jobs:j.cancel()
                    print('Failed',e,flush=True)
                    raise
                print(json.dumps(line),file=out)
        print(json.dumps(dict(finished=time.time())),file=out)
    return assemble(tag,log)
if __name__=='__main__':
    tag,mode=sys.argv[1:]
    if mode=='launch':d=launch(tag)
    else:
        assert mode=='check'
        d=assemble(tag,'results/'+tag+'.roots')
    dst=Path('results/'+tag+'.json')
    if dst.exists():
        a=json.loads(dst.read_text())
        assert d['sha256']==a['sha256'] and [r[1] for r in d['trace']]==[r[1] for r in a['trace']]
        print('agreed with previous result',flush=True)
    else:dst.write_text(json.dumps(d,indent=2,sort_keys=True)+'\n')
