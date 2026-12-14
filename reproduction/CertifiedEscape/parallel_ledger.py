"""Run every ledger stage in isolated workspaces, sharing an overall CPU budget.
Use verify.py --level all for a new evaluation of the large differential sweeps.
"""
import argparse, json, multiprocessing, time
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import verify as v
if not __debug__:raise RuntimeError('Assertions required')
# Cover the same two independent cascade implementations as verify.cascade.
# Each part must reproduce its ordered subset of the recorded lines exactly.
cascade_parts={
    'init':('initial','joins.py','all','1'),
    **{'start-'+str(j):('other-init','opening_group.py',str(j)) for j in range(7)},
    'weak':('flow','verify_arc.py','weak'),
    'strict':('flow','verify_arc.py','strict'),
    'alt-weak':('other-flow','other.py','weak'),
    'alt-strict':('other-flow','other.py','strict'),
    'negative':('negative','negative.py')
}
def cascade_piece(tag):
    out,*arguments=cascade_parts[tag]
    with v.work('cascade') as d:
        data=v.run(d,*arguments,silent=True)
        reference=(d/'results'/(out+'.log')).read_text()
        if out in ('flow','other-flow'):
            mode=arguments[-1]
            lines=reference.splitlines(True)
            assert all(t.split()[1] in ('weak','strict') for t in lines)
            assert lines==sorted(lines,key=lambda t:t.split()[1]=='strict')
            reference=''.join(t for t in lines if t.split()[1]==mode)
            floor={'weak':'1729888986776','strict':'1730122527596'}[mode]
            last=data.splitlines()[-1].split()
            if out=='flow':assert last[:5]==['CASCADE_PASS',mode,'2536','202880',floor]
            else:assert last==['ALT_CASCADE_PASS',mode,'2536',floor]
        elif out=='initial':assert data.splitlines()[-1]=='JOINS_PASS 25218816'
        elif out=='other-init':
            assert data.split()==['ALT_GROUP_PASS',arguments[-1],'4608','24']
            assert reference.split()==['ALT_INITIAL_PASS',str(7*4608),str(7*24)]
            print(data.strip(),flush=True)
            return
        else:assert out=='negative' and data.count('REJECT ')==55
        assert data==reference
        print(data.splitlines()[-1],flush=True)

def unit(key):
    stage,tag=key
    t=time.monotonic()
    if stage=='cascade':cascade_piece(tag)
    elif stage=='strict':
        assert tag
        v.strict('ledger',1,[tag])
    elif stage=='masslift':
        assert tag
        v.masslift(single=tag)
    elif stage in ('rejected','witness','mission','localgain','frontier','entry','rate','compact','affine'):
        assert tag is None
        getattr(v,stage)()
    else:
        assert tag is None and stage in v.stages
        getattr(v,stage)('ledger',1)
    return key,round(time.monotonic()-t,2)
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=1)
    jobs=parser.parse_args().jobs
    assert 1<=jobs<=32
    start=time.monotonic()
    v.files()
    v.index()
    v.table_replay()
    order=['cascade','masslift','layers','plain8','plain12','four','frontier','window','localgain','strict','compact','rate','mass','rejected','entry','mission','affine','witness','plateau']
    assert sorted(order)==sorted(v.stages)
    tags=[x['id'] for x in v.csvdata((v.R/'clearance-curve.csv').read_bytes())]
    assert len(set(tags))==len(tags)>0
    offsets=json.loads((v.R/'offset.json').read_text())
    assert offsets and set(offsets)<=set(tags)
    heaviest=sorted(offsets,key=lambda t:-offsets[t]['transport']['nodes'])
    tasks=[('cascade','init'),('layers',None)]
    tasks.extend(('masslift',t) for t in heaviest)
    tasks.extend(('cascade','start-'+str(j)) for j in range(7))
    tasks.extend(('cascade',k) for k in ('alt-weak','alt-strict','weak','strict'))
    batches={'strict':tags,'cascade':list(cascade_parts),'masslift':heaviest}
    tasks+=[(s,t) for s in order for t in batches.get(s,[None])
            if (s,t) not in tasks]
    assert len(set(tasks))==len(tasks)==len(order)-3+len(tags)+len(cascade_parts)+len(offsets)
    assert {t for s,t in tasks if s=='cascade'}==set(cascade_parts)
    assert {t for s,t in tasks if s=='masslift'}==set(offsets)
    assert {t for s,t in tasks if s=='strict'}==set(tags)
    assert {s for s,t in tasks}==set(order)
    done=set()
    ctx=multiprocessing.get_context('spawn')
    with ProcessPoolExecutor(max_workers=jobs,mp_context=ctx) as pool:
        futures={pool.submit(unit,k):k for k in tasks}
        for fut in as_completed(futures):
            k,elapsed=fut.result()
            assert k==futures[fut] and k not in done
            done.add(k)
            print('REVIEWED',k,elapsed,len(done),'of',len(tasks),flush=True)
    assert done==set(tasks)
    assert {t for s,t in done if s=='cascade' and t.startswith('start-')}=={'start-'+str(j) for j in range(7)}
    print('ALT_INITIAL_PASS',7*4608,7*24,flush=True)
    v.files()
    print('PARALLEL_LEDGER_PASS',len(order),'stages',len(tags),'incoming graphs',round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':main()
