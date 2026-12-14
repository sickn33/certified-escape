"""Portable replay of one or more final-outbound-time cases in clean directories."""
import sys,subprocess,tempfile,os,csv,hashlib,shutil,json,argparse
from pathlib import Path
assert __debug__
ROOT=Path(__file__).resolve().parent
def get(path):return json.loads(Path(path).read_text())
def manifest():
    return {int(h):tags for h,tags in get(ROOT/'families.json').items()}
def setup(where,h):
    common=('build.sh mp.h deadline.cpp best.json grid.py replay.py inlet.py history.py past.json radius.py '
            'sections.py report.py parallel.py audit4.py audit4.cpp clear.py affine_limit.py audit_limit.py cases.py negative4.py t11.net families.json')
    for f in common.split():shutil.copyfile(ROOT/f,where/f)
    (where/'path/results').mkdir(parents=True)
    for f in ('rational.py','independent.py','power.py',f'results/arc{h:02d}.json'):
        shutil.copyfile(ROOT/'path'/f,where/'path'/f)
    (where/'results').mkdir()
    for t in manifest()[h]:
        for f in (t+'.net','results/'+t+'.roots','results/'+t+'.json'):
            shutil.copyfile(ROOT/f,where/f)
    (where/'horizon').write_text('%02d\n'%h)
    body=(where/'deadline.cpp').read_text().split('int main(int argc,char**argv)')
    assert len(body)==2
    (where/'audit4_core.h').write_text(body[0])
def refinements(h):
    order=get(ROOT/'improved/jobs.json')
    order.update(get(ROOT/'localized/jobs.json'))
    return [(t,entry['slot']) for t,entry in order.items() if entry['h']==h]
def prepare_refined(where,h,tag,slot):
    assert (tag,slot) in refinements(h)
    src=ROOT/'improved'
    shutil.copyfile(where/'sections.py',where/'original.py')
    for f in ('check_lift.py','lift.py','sections.py','parallel.py',tag+'.net','results/'+tag+'.roots','results/'+tag+'.json'):
        origin=ROOT/'localized' if slot=='local' and (f.startswith('results/') or f.endswith('.net')) else src
        shutil.copyfile(origin/f,where/f)
    if slot=='local':
        shutil.copyfile(src/'second.json',where/'polished.json')
        shutil.copyfile(src/'sections.py',where/'previous.py')
        src=ROOT/'localized'
        shutil.copyfile(src/('accepted%02d.json'%h),where/'accepted.json')
        for f in ('sections.py','parallel.py','deficit.py','alternate_proof.py','check_local.py'):
            shutil.copyfile(src/f,where/f)
    else:shutil.copyfile(src/(slot+'.json'),where/'polished.json')
    if slot in ('second','local'):
        shutil.copytree(src/'limit',where/'limit')
        for name in ('trace.py','alternate.py'):shutil.copyfile(ROOT/'improved/limit'/name,where/'limit'/name)
    a=manifest()[h][1]
    assert a.startswith('af')
    shutil.copyfile(where/(a+'.net'),where/'affine.net')
    (where/'families.json').write_text(json.dumps({h:[tag]}))
def one(level,workers):
    from report import settings,target,evaluate,term,sha,edges,Q,MU,RSOI,speed
    from parallel import assemble
    import audit4,negative4
    from concurrent.futures import ThreadPoolExecutor
    import rational,independent,math
    for prog in ['deadline','audit4']:subprocess.run(['sh','build.sh',prog],check=True)
    h=target();tags=manifest()[h]
    f=get(f'path/results/arc{h:02d}.json')
    flight=rational.certify(f)
    lower=flight['lower_um_s']
    assert f['target']==h and flight['exit_floor_nm_s']==independent.replay(f,h)
    opt=settings(h)
    assert Q(h,100)==opt['T']
    scalar=math.isqrt(int(opt['scalar']*MU/RSOI*10**12))+1
    print('HORIZON',h,'WITNESS_nm_s',flight['exit_floor_nm_s'],'SCALAR_mm_s',scalar,flush=True)
    from affine_limit import direct
    from audit_limit import test,tests
    floor=direct(h)
    assert floor==tests[h] and test(h,floor) and not test(h,floor+1000)
    print('TIMED_AFFINE_LOWER',h,floor,flush=True)
    refined=Path('polished.json').is_file()
    if refined:
        from check_lift import check_all
        check_all()
        if Path('accepted.json').is_file():
            from check_local import check
            check()
        if Path('limit').is_dir():
            from limit.trace import tests as probes
            probe_data=probes(h)
            assert probe_data==get('limit/probe-results.json')[[5,8,10,12].index(h)]
    results=[]
    for tag in tags:
        net=Path(tag+'.net')
        v=list(map(float,net.read_text().split()))
        assert len(v)==69 and all(math.isfinite(x) and abs(x)<=100 for x in v)
        if tag==tags[0] and not refined:assert not any(v[56:])
        if tag.startswith('af'):assert not any(v[56:64])
        if tag in tags[2:] or refined:assert any(v[56:64])
        old=get('results/'+tag+'.json')
        assert old['tag']==tag and old['sha256']==sha(net.read_bytes())
        replica=assemble(tag,'results/'+tag+'.roots')
        assert replica==old,(tag,replica,old)
        rerun=level=='all' or (level=='final' and tag==tags[-1])
        if rerun:
            # No record from a previous proof can authorize a skipped root.
            if workers==1:fresh=evaluate(tag)
            else:
                def part(i):return evaluate(tag,i,i+1)
                with ThreadPoolExecutor(workers) as pool:
                    blocks=list(pool.map(part,range(64)))
                fresh=dict(tag=tag,sha256=sha(net.read_bytes()),trace=term(net))
                for key in ['inflow_boxes','inflow_margin']:fresh[key]=blocks[0][key]
                fresh['terminal_boxes']=sum(x[2] for x in fresh['trace'])
                for key,fn in [('rate_hi',max),('hjb_boxes',sum),('dq_lo',min),('B_lo',min)]:
                    fresh[key]=fn(x[key] for x in blocks)
            assert fresh==old,(tag,fresh,old)
            print('DIRECT_PASS',tag,fresh['hjb_boxes'],flush=True)
        assert len(old['trace'])==1 and old['trace'][0][0]==h
        mm=old['trace'][0][1]
        if tag.startswith('af'):assert mm>floor
        if refined and Path('limit').is_dir():
            weak,strong=[v['trace_floor_nm_s'] for v in probe_data]
            assert weak>lower*1000 and 0<mm*10**6-strong<64000000
            print('TRACE_WIDTH_UPPER_NM_S',h,mm*10**6-strong,flush=True)
        if tag==tags[-1]:assert mm+15000<floor
        audit4.configure(tag)
        nodes,tight=audit4.terminal(tag,mm)
        if tag==tags[-1]:
            assert mm*1000-lower<1000000 and mm*1000>lower
            print('POINT_DIAGNOSTIC',tag,audit4.derivatives(tag),flush=True)
        row=dict(T_hundredths=h,case=tag,witness_um_s=lower,affine_floor_mm_s=floor,scalar_mm_s=scalar,upper_mm_s=mm,gap_um_s=mm*1000-lower,
                 hjb_boxes=old['hjb_boxes'],inlet_boxes=old['inflow_boxes'],terminal_boxes=old['terminal_boxes'],
                 arb_terminal_boxes=nodes,arb_within_mm=tight,rate_upper=old['rate_hi'],inlet_margin=old['inflow_margin'],sha256=old['sha256'])
        row.update(shifted_mm_s='',shifted_gap_um_s='',linear_1e6='',quadratic_1e6='',shifted_arb_nodes='',shifted_within_mm='',
                   floor0_nm_s='',floor1_nm_s='',delta0_nm_s='',delta1_nm_s='')
        if refined and Path('limit').is_dir():
            from clear import prove
            row.update(prove(tag,old))
            shift=row['shifted_mm_s']
            assert 0<shift*1000-lower<mm*1000-lower
            assert 0<shift*10**6-weak and 0<strong-weak
            row.update(shifted_gap_um_s=shift*1000-lower,floor0_nm_s=weak,floor1_nm_s=strong,
                       delta0_nm_s=shift*10**6-weak,delta1_nm_s=mm*10**6-strong)
        results.append(row)
    negative4.tests(tags[-1])
    Path('out.json').write_text(json.dumps(results,indent=2)+'\n')
def main(level,workers,choices):
    allrows=[]
    for h in choices:
        branches=[(None,None)]+refinements(h)
        for tag,slot in branches:
            with tempfile.TemporaryDirectory(prefix='time-case-') as tmp:
                world=Path(tmp);setup(world,h)
                if slot:prepare_refined(world,h,tag,slot)
                stage=level
                if stage=='final' and (tag,slot)!=branches[-1]:stage='ledger'
                subprocess.run([sys.executable,'-u','cases.py','--in-place','--level',stage,'--jobs',str(workers)],check=True,cwd=world)
                allrows.extend(get(world/'out.json'))
        same=[r for r in allrows if r['T_hundredths']==h]
        assert same[-1]['upper_mm_s']==min(r['upper_mm_s'] for r in same)
    print('CLOSED',len(allrows),'four-dimensional checks',flush=True)
    return allrows
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--level',choices=['ledger','final','all'],default='all')
    p.add_argument('--jobs',type=int,default=1)
    p.add_argument('--horizons',type=int,nargs='+',default=list(manifest()))
    p.add_argument('--in-place',action='store_true',help=argparse.SUPPRESS)
    p.add_argument('--csv')
    a=p.parse_args()
    assert 1<=a.jobs<=32
    if a.in_place:one(a.level,a.jobs)
    else:
        rr=main(a.level,a.jobs,a.horizons)
        if a.csv:
            with open(a.csv,'w',newline='') as f:
                out=csv.DictWriter(f,fieldnames=rr[0].keys(),lineterminator='\n')
                out.writeheader();out.writerows(rr)
