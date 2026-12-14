"""Recompute the uniform obstruction. Each slab is checked in two bases.
Use --generate in a separate working copy only for the optional discovery run.
"""
import argparse,gzip,hashlib,json,sys,time,os
from concurrent.futures import ProcessPoolExecutor,as_completed
from fractions import Fraction
from pathlib import Path
import intervals,second
if not __debug__:raise RuntimeError('Assertions required')
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def validate(slabs):
    assert len(slabs)>=3 and slabs[0][0]==0 and slabs[-1]==(230000,-1)
    assert all(0<=a<b<=230000 and b==n for (a,b),(n,m) in zip(slabs,slabs[1:]))
    assert len(set(slabs))==len(slabs)
def run(args):
    i,left,right,build=args
    file=Path('segments')/f'part{i:03d}.json.gz'
    if build:
        from produce import create
        if not file.exists():create(left,right,file)
    ref=json.load(open('improved.json'))
    data=json.load(gzip.open(file))
    a=intervals.verify(ref,data,left,right)
    d=second.audit(ref,data,left,right)
    assert d==(a["trace_floor_nm_s"],a["launch_segments"],a["outgoing_segments"])
    assert d[0]>=1731*10**9
    return i,left,right,*d,digest(file)
def replay(jobs,generate):
    plan=[tuple(map(int,row.split(','))) for row in Path('plan.csv').read_text().splitlines()]
    validate(plan)
    assert 1<=jobs<=64
    print('START',len(plan),digest('plan.csv'),digest('improved.json'),flush=True)
    Path('segments').mkdir(exist_ok=True)
    seen={}
    with ProcessPoolExecutor(jobs) as pool:
        calls={pool.submit(run,(i,left,right,generate)):i for i,(left,right) in enumerate(plan)}
        for f in as_completed(calls):
            try:
                row=f.result()
            except Exception as e:
                import traceback
                print('FAILED',calls[f],repr(e),flush=True)
                traceback.print_exc()
                continue
            assert row[0]==calls[f] and row[0] not in seen and row[1:3]==plan[row[0]]
            seen[row[0]]=row
            print('PASS',*row,flush=True)
    missing=set(range(len(plan)))-set(seen)
    if missing:raise RuntimeError(('incomplete',sorted(missing)))
    data=[seen[i] for i in range(len(plan))]
    minimum=min(q[3] for q in data)
    print('UNIFORM_FLOOR',len(data),minimum,sum(q[4] for q in data),sum(q[5] for q in data),flush=True)
    return data
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--jobs',type=int,default=1)
    a.add_argument('--generate',action='store_true')
    r=a.parse_args()
    replay(r.jobs,r.generate)
