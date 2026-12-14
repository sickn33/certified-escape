"""Independent replay dispatcher. Uses isolated work directories. Never trains or edits the inputs."""
from integrity import *
import subprocess,shutil,tempfile,argparse,os,time
from contextlib import contextmanager
PY=sys.executable
if not __debug__:raise RuntimeError('Assertions required')
@contextmanager
def work(area=None):
    with tempfile.TemporaryDirectory(prefix='escape-'+(area or 'test').replace('/','-')+'-') as name:
        d=Path(name)
        if area:shutil.copytree(E/area,d,dirs_exist_ok=True)
        yield d
def run(d,*cmd,silent=False):
    print('RUN',*(str(w.name) if isinstance(w,Path) else str(w) for w in cmd),flush=True)
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    for key in ('TRACE','COUNTCAP','LOGCAP','PYTHONOPTIMIZE','PYTHONPATH'):env.pop(key,None)
    a=subprocess.run([PY,'-u',*cmd],cwd=d,env=env,stdout=subprocess.PIPE if silent else None,text=True,check=True)
    return a.stdout
def table_replay():
    with work() as d:
        shutil.copytree(R,d/'results')
        shutil.copyfile(ROOT/'tables.py',d/'tables.py')
        run(d,'tables.py')
        shutil.copyfile(ROOT/'curve.py',d/'curve.py')
        run(d,'curve.py')
        assert (d/'results/curve.csv').read_bytes()==(R/'curve.csv').read_bytes()
        for f in ('values.tex','results/mainrows.tex','results/timerows.tex','results/costrows.tex'):
            assert (d/f).read_bytes()==(ROOT/f).read_bytes()
    print('NUMERICAL_TABLES_MATCH')
    if (R/'reruns.csv').is_file():
        import reruns
        reruns.check()
    with work() as d:
        result=run(d,E/'alternate/record.py',silent=True)
        assert result.splitlines()[-1].startswith('ALTERNATE_RECORD_PASS ')
        print(result.strip(),flush=True)
def witness():
    with work('witness') as d:
        raw=json.loads(run(d,'verify.py',silent=True))
        assert raw==json.loads((R/'flight.json').read_text())
        assert raw['exit_floor_nm_s']==1729775385283
        run(d,'negative.py')
    print('FLIGHT_DIRECT_PASS',raw['exit_floor_nm_s'],flush=True)
def entry():
    with work() as d:
        for folder in ('entry','witness'):
            shutil.copytree(E/folder,d/folder)
        p=d/'entry'
        first=run(p,'check.py',silent=True)
        assert first==(p/'results/entry.jsonl').read_text()
        second=run(p,'independent.py',silent=True)
        assert second==(p/'results/independent.log').read_text()
        primary=[json.loads(line) for line in first.splitlines()]
        goals={'near':(672292016,1730797134873),'far':(68143272,1732419589970)}
        assert len(primary)==len(second.splitlines())==2 and {z['name'] for z in primary}==set(goals)
        for obj,line in zip(primary,second.splitlines()):
            t=obj['name']
            assert (obj['entry_excess_floor_1e9'],obj['exit_floor_nm_s'])==goals[t]
            assert obj['thrust_min_floor_1e24']>0 and obj['pieces']==4096
            assert line.split()==[t,'4096',*map(str,goals[t])]
        neg=run(p,'negative.py',silent=True)
        assert neg==(p/'results/negative.log').read_text()
        assert neg.splitlines()[-1]=='ENTRY_NEGATIVE_PASS 21' and neg.count('REJECT ')==21
    print('ENTRY_DOUBLE_PASS',goals,flush=True)
def rate():
    with work() as d:
        for folder in ('ratecost','witness'):
            shutil.copytree(E/folder,d/folder)
        p=d/'ratecost'
        value=json.loads(run(p,'check.py',silent=True))
        assert value==json.loads((p/'results/proof.json').read_text())
        assert value['trace_floor_nm_s']==1730022421727
        r=run(p,'independent.py',silent=True)
        assert r.split()==['RATE_BERNSTEIN_PASS','4096','0','1','4095','1730022421727']
        assert r==(p/'results/independent.txt').read_text()
        r=run(p,'negative.py',silent=True)
        assert r.splitlines()[-1]=='RATE_NEGATIVE_PASS 10' and r.count('REJECT ')==10
        print('STRICT_TRACE_FLOOR_PASS',value['trace_floor_nm_s'],flush=True)
def affine():
    with work('affine') as d:
        run(d,'separate.py')
        run(d,'audit.py')
def compact():
    with work('secant') as d:
        sign=run(d,'positive.py',silent=True)
        assert sign.splitlines()==['POSITIVE_GRID 3/40 720 roots 720 remaining 7/5000','REJECT H','REJECT U']
        print(sign.strip(),flush=True)
        obj=json.loads(run(d,'orthogonal.py',silent=True))
        assert obj==json.loads((d/'results/candidate.json').read_text())
        assert obj['trace_floor_nm_s']==1730851169312
        for name,expected in [('radial','COMPACT_POWER_FLOOR 1730851169312 nm/s 14336 1254'),('ordinate','TENSOR_SLOPE 1275 strict_surplus_ppb 597092'),('substitute','SUBSTITUTED_SLOPE 1275')]:
            data=run(d,name+'.py',silent=True)
            assert data==(d/('results/'+name+'.txt')).read_text() and data.strip()==expected
            print(expected,flush=True)
        alt=json.loads(run(d,'orthogonal.py','curved',silent=True))
        assert alt==json.loads((d/'results/curved.json').read_text())
        assert alt['trace_floor_nm_s']==1730313305687
        check=run(d,'radial.py','curved',silent=True)
        assert check==(d/'results/curved-power.txt').read_text()
        assert check.strip()=='CURVED_POWER_FLOOR 1730313305687 nm/s 14336 1254'
        print(check.strip(),flush=True)
        rows=csvdata((R/'clearance-curve.csv').read_bytes())
        tags={r['id'] for r in rows}
        assert len(tags)==len(rows) and {'c09','c18'}<=tags
        for tag in sorted(tags):
            name='clearance-'+tag
            net=tag+'.net'
            with zipfile.ZipFile(E/'strict'/(name+'.zip')) as z:
                (d/net).write_bytes(z.read(name+'/'+net))
            if tag=='c09':
                fail=run(d,'negative.py',net,silent=True)
                assert fail==(d/'results/negative.txt').read_text()
                assert fail.count('REJECT ')==15 and fail.splitlines()[-1]=='COMPACT_NEGATIVE_PASS 15'
                print('COMPACT_NEGATIVE_PASS 15')
                fail=run(d,'negative.py',net,'curved',silent=True)
                assert fail==(d/'results/curved-negative.txt').read_text()
                assert fail.count('REJECT ')==15 and fail.splitlines()[-1]=='CURVED_NEGATIVE_PASS 15'
                print('CURVED_NEGATIVE_PASS 15')
            opts={'c09':[],'c18':['--range']}.get(tag,['--extended'])
            result=run(d,'amplitude.py',*opts,net,silent=True)
            out=result.splitlines()
            kind='MATCHED_RANGE' if opts else 'MATCHED_CUBE'
            assert out[-1].split()[:3]==[kind,tag,digest(d/net)]
            if opts==['--extended']:
                assert [l.split()[:3] for l in out[:2]]==[['ENTRY_RANGE','-7/25','-13/50'],['ENTRY_RANGE','-9/50','-4/25']]
            if tag in ('c18','c22'):
                assert any(l.startswith('SYMMETRIC_BUDGET_EXCEEDED '+tag+' ') for l in out)
            print(result.strip(),flush=True)
    print('COMPACT_PASS',obj['trace_floor_nm_s'],flush=True)
def fixed():
    with work('masswall') as d:
        f=json.loads(run(d,'barrier_floor.py',silent=True))
        assert f==json.loads((R/'fixed.json').read_text())
        a=run(d,'power_check.py',silent=True)
        assert a.split()==['POWER_TRACE_FLOOR','1731086650825','nm/s','14336','1254']
        print('FIXED_DIRECT_PASS',f['trace_floor_nm_s'],flush=True)
def mass(level,jobs):
    fixed()
    with work('hinge') as d:
        run(d,'negative.py')
        newer='results/recheck.log'
        if level!='ledger':
            a=run(d,'check_all.py','--jobs',str(jobs),silent=True)
            print(a.splitlines()[-1],flush=True)
            newer='fresh.log'
            (d/newer).write_text(a)
        run(d,'compare.py','results/generation.log',newer,'fresh.csv')
        assert (d/'fresh.csv').read_bytes()==(R/'hinges.csv').read_bytes()
        proof=run(d,'robust.py','fresh.csv',silent=True)
        assert proof.splitlines()==(d/'results/robust.log').read_text().splitlines()
        assert 'AT_ONE_HALF_NM_S 1730296261737 1730381047431' in proof.splitlines()
        print(proof.splitlines()[-1],flush=True)
    print('MASS_PASS',level,flush=True)
def layers(level,jobs):
    with work('layers') as d:
        for arguments,out in [(('joins.py','all',str(jobs)),'join1'),(('layers.py','all'),'pair'),(('other.py','init',str(jobs)),'otherjoins'),(('other.py','all'),'other'),(('negative.py',),'negative')]:
            data=run(d,*arguments,silent=True)
            assert data==(d/'results'/(out+'.log')).read_text(),(arguments,data[-250:])
            print(data.splitlines()[-1],flush=True)
            if out=='pair':
                a={t[1]:int(t[4]) for t in (l.split() for l in data.splitlines()) if t[0]=='PAIR_PASS'}
                assert a=={'weak':1729972568269,'strict':1730217597087}
            if out=='other':
                b={t[1]:int(t[3]) for t in (l.split() for l in data.splitlines()) if t[0]=='ALT_PAIR_PASS'}
                assert b==a
            if out=='negative':assert data.count('REJECT ')==23
    print('TWO_LAYER_PASS',a,flush=True)
def cascade(level,jobs):
    with work('cascade') as d:
        for arguments,out in [(('joins.py','all',str(jobs)),'initial'),(('verify_arc.py','all'),'flow'),(('other.py','init',str(jobs)),'other-init'),(('other.py','all'),'other-flow'),(('negative.py',),'negative')]:
            data=run(d,*arguments,silent=True)
            assert data==(d/'results'/(out+'.log')).read_text(),(arguments,data[-250:])
            print(data.splitlines()[-1],flush=True)
            if out=='initial':assert data.splitlines()[-1]=='JOINS_PASS 25218816'
            if out=='flow':
                a={t[1]:int(t[4]) for t in (l.split() for l in data.splitlines()) if t[0]=='CASCADE_PASS'}
                assert a=={'weak':1729888986776,'strict':1730122527596}
            if out=='other-init':assert data.split() == ['ALT_INITIAL_PASS','32256','168']
            if out=='other-flow':
                b={t[1]:int(t[3]) for t in (l.split() for l in data.splitlines()) if t[0]=='ALT_CASCADE_PASS'}
                assert b==a
            if out=='negative':assert data.count('REJECT ')==55
    print('THREE_LAYER_PASS',a,flush=True)
def window(level,jobs):
    with work('window') as d:
        result=run(d,'replay_window.py',level,str(jobs),E/'four',silent=True)
        assert result.splitlines()[-1].split()==['CONTINUUM_PASS',level,'28','410','136372','33314','892']
        print(result.strip(),flush=True)
def plain8(level,jobs):
    with work('plain8') as d:
        run(d,'recheck.py','--level',level,'--jobs',str(jobs))
def plain12(level,jobs):
    src=E/'plain12/width12.zip'
    with work() as d:
        run(d,E/'replay/plain12.py',src,digest(src),str(jobs),level)
    with work() as d:
        out=run(d,E/'rawtrial/recheck_b10.py',src,E/'rawtrial',str(jobs),'ledger' if level=='ledger' else 'direct',silent=True)
        assert 'B10_LEDGER '+digest(E/'rawtrial/b10.net')+' 11615884' in out
        if level!='ledger':assert out.splitlines()[-1].endswith(' 11615884 1734106 1733792')
        print(out.splitlines()[-1],flush=True)
def rejected():
    for row in csvdata((R/'case319-curve.csv').read_bytes()):
        tag=row['id']
        if not tag.startswith('c') or row['ceiling_mm_s']:continue
        if row['decision']=='identical to c18':
            assert tag=='c23'
            print('DUPLICATE_WEIGHT',tag,row['network_sha256'],flush=True)
            continue
        with work('rejected/'+tag) as d:
            output=run(d,'refute.py',tag,silent=True)
            assert 'MARGIN_REJECTED '+tag+' '+row['network_sha256']+' ' in output
            print(output.splitlines()[-1],flush=True)
def strict(level,jobs,tags):
    rows=csvdata((R/'clearance-curve.csv').read_bytes())
    alltags=[row['id'] for row in rows]
    top=min(rows,key=lambda a:int(a['ceiling_mm_s']))['id']
    dates=json.loads((R/'offset.json').read_text()).values()
    chosen={min(dates,key=lambda d:d['gap_um_s'])['tag'],max(dates,key=lambda d:d['lower_microdays'])['tag']}
    chosen.add(min(rows,key=lambda a:int(a['strict_ceiling_mm_s']))['id'])
    chosen.add(min(json.loads((R/'bands.json').read_text()).values(),key=lambda d:d['upper_width_nm_s'])['tag'])
    selected=tags or (alltags if level!='final' else sorted({top,'c08','c09','c11','c18'}|chosen))
    assert selected and len(set(selected))==len(selected) and set(selected)<=set(alltags)
    if 'c21' in selected:
        with work() as d:
            data=run(d,E/'replay/test_parallel_trees.py',silent=True)
        assert data.strip().endswith('SCHEDULER_PASS 80 1604 6')
        print('SCHEDULER_PASS 80 1604 6',flush=True)
    for tag in selected:
        src=E/'strict'/('clearance-'+tag+'.zip')
        with work() as d:
            run(d,E/'replay/strict.py',src,digest(src),str(jobs),'ledger' if level=='ledger' else 'direct')
            folder=d/src.stem/('case319-'+tag)
            independent=run(folder,E/'replay/point_check.py',tag,silent=True)
            assert independent.strip().splitlines()[-1].split()==['POINT_CROSSCHECK',tag,'1441','4']
            print(independent.strip(),flush=True)
def plateau(level,jobs):
    with work('plateau') as d:
        tags=['c09']
        if level=='all':
            tags=sorted(p.stem for p in (d/'results').glob('c*.remote'))
        for tag in tags:
            old=(d/'results'/(tag+'.remote')).read_text().splitlines()[-1]
            assert old.startswith('RESTRICTED_PASS ')
            record=json.loads(old.split(' ',1)[1])
            assert record['hash']==digest(d/(tag+'.net'))
            assert len(record['cells'])==18 and all(len(r)==20 for r in record['cells'])
            assert sum(map(sum,record['cells']))==record['hjb']
            if tag=='c09':
                assert record['hjb']==2996666 and record['strict'][2]==1730705 and record['shifted']['ceiling_mm_s']==1730588
                assert int((d/'results/c09.txt').read_text().split()[3])==49708
            slope=run(d,'slope23.py',tag,silent=True)
            assert slope.splitlines()==(d/'results'/(tag+'.slope23')).read_text().splitlines()
            print(slope.strip(),flush=True)
            run(d,'slope.py',tag,'slope.csv')
            assert (d/'slope.csv').read_bytes()==(d/'results'/(tag+'.slope.csv')).read_bytes()
            if level!='ledger':
                a=run(d,'full.py',tag,str(jobs),silent=True)
                result=a.splitlines()[-1]
                assert result.startswith('RESTRICTED_PASS ')
                fresh=json.loads(result.split(' ',1)[1])
                assert record==fresh
                # Check the tail component on its own and compare all 360 counts.
                run(d,'freeze.py')
                subprocess.run(['sh','build.sh','frozen'],cwd=d,check=True)
                q=subprocess.run(['./frozen','0','18',tag+'.net','1'],input=(d/'grid.in').read_text(),env=dict(os.environ,TRACE='1',COUNTCAP='1'),cwd=d,text=True,capture_output=True,check=True)
                assert q.stdout.split()==(d/'results'/(tag+'.txt')).read_text().split()
                assert q.stderr.split()==(d/'results'/(tag+'.cells')).read_text().split()
            print('PLATEAU_PASS',level,tag,record['hjb'],record['strict'][2],flush=True)
def four(level,jobs):
    with work('four') as d:
        run(d,'retrain.py')
        run(d,'cases.py','--level',level,'--jobs',str(jobs),'--csv','new.csv')
        assert (d/'new.csv').read_bytes()==(R/'timed.csv').read_bytes()
    print('TIMED_PASS',level,flush=True)
def mission():
    with work() as d:
        for folder in ('mission','witness','four/path'):
            shutil.copytree(E/folder,d/folder)
        p=d/'mission'
        subprocess.run(['sh','build.sh','fixed'],cwd=p,check=True)
        result=json.loads(run(p,'full_power.py',silent=True))
        assert result==json.loads((p/'results/full.json').read_text())
        assert result['full_days_exact']=='82179727/271872'
        assert run(p,'crosscheck.py',silent=True).split()==['BRIDGE_BALL_PASS','256','160','5']
        records=json.loads((R/'mission.json').read_text())
        for tag,test in records.items():
            n=str(test['excess_ppm'])
            current=json.loads(run(p,'mass_window.py',tag,n,silent=True))
            assert current==test and test['target_nm_s']==1729775385000
            assert test['fixed_nm_s'][1]<1729775385000
            assert run(p,'negative.py',tag,n,silent=True).strip().endswith('MISSION_NEGATIVE_PASS 9')
            print('MISSION_PASS',tag,n,test['lower_microdays'],test['upper_microdays'],flush=True)
def masslift(single=None):
    records=json.loads((R/'offset.json').read_text())
    assert records and (single is None or single in records)
    for tag,test in records.items():
        if single is not None and tag!=single:continue
        with work('masslift') as p:
            k=str(test['offset_ppm'])
            n=str(test['excess_ppm'])
            shutil.copyfile(p/('dual-'+tag+'.cpp'),p/'dual.cpp')
            run(p,'derive.py')
            for name in ('lift','shift_tent','section'):
                subprocess.run(['sh','build.sh',name],cwd=p,check=True)
            current=json.loads(run(p,'proof.py',tag,k,n,silent=True))
            assert current==test and test['target_nm_s']==1729775385000
            assert test['wet']['nm_s'][1]<1729775385000
            neg=run(p,'negative.py',tag,silent=True)
            assert neg==(p/'results'/(tag+'.negative')).read_text()
            assert neg.strip().endswith('LIFT_NEGATIVE_PASS 18') and neg.count('REJECT ')==18
            print('MASS_OFFSET_PASS',tag,k,n,test['transport']['nodes'],test['contact']['nodes'],test['exit']['mm_s'],test['lower_microdays'],flush=True)
def localgain():
    with work('localgain') as p:
        for name in ('tent','section'):
            subprocess.run(['sh','build.sh',name],cwd=p,check=True)
        for tag,test in json.loads((R/'tent.json').read_text()).items():
            n=str(test['excess_ppm'])
            current=json.loads(run(p,'proof.py',tag,n,silent=True))
            assert current==test and test['target_nm_s']==1729775385000
            assert test['wet']['nm_s'][1]<1729775385000
            assert run(p,'negative.py',tag,n,silent=True).strip().endswith('TENT_NEGATIVE_PASS 12')
            print('LOCAL_PASS',tag,n,test['contact']['nodes'],test['shifted']['mm_s'],test['lower_microdays'],flush=True)
def frontier():
    with work('frontier') as p:
        for name in ('contact','envelope'):
            subprocess.run(['sh','build.sh',name],cwd=p,check=True)
        a=json.loads(run(p,'family.py',silent=True))
        assert a==json.loads((p/'results/family.json').read_text())
        assert a['positive_thrust_coefficients']==1484800
        b=run(p,'power.py',silent=True)
        assert b==(p/'results/power.txt').read_text() and b.split()==['POWER_PASS','1484800']
        for tag,test in json.loads((R/'bands.json').read_text()).items():
            args=[str(test[x]) for x in ('transport_ppm','intercept_mm_s','loss_m_s','upper_parameter_ppm')]
            assert json.loads(run(p,'bounds.py',tag,*args,silent=True))==test
            neg=run(p,'negative.py',tag,silent=True)
            assert neg==(p/'results'/(tag+'.negative')).read_text()
            assert neg.strip().endswith('FRONTIER_NEGATIVE_PASS 31') and neg.count('REJECT ')==31
            print('FRONTIER_PASS',tag,*args,test['upper_width_nm_s'],flush=True)
stages=['witness','mission','localgain','masslift','frontier','entry','rate','mass','layers','cascade','compact','affine','plain8','plain12','rejected','strict','plateau','four','window']
def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--level',choices=['ledger','final','all'],default='final')
    a.add_argument('--only',choices=stages,nargs='+')
    a.add_argument('--tags',nargs='+',help='subset of the C series, together with --only strict')
    a.add_argument('--jobs',type=int,default=1)
    a.add_argument('--check-files',action='store_true')
    r=a.parse_args();assert 1<=r.jobs<=32
    assert not r.tags or (r.only==['strict'] and not r.check_files)
    assert r.only is None or len(r.only)==len(set(r.only))
    files();index();table_replay()
    if r.check_files:
        print('FILES_ONLY No differential replay requested')
        return
    start=time.monotonic()
    for stage in r.only or stages:
        t=time.monotonic()
        print('BEGIN_STAGE',stage,r.level,flush=True)
        if stage=='strict':strict(r.level,r.jobs,r.tags)
        elif stage in ('rejected','witness','mission','localgain','masslift','frontier','entry','rate','compact','affine'):globals()[stage]()
        else:globals()[stage](r.level,r.jobs)
        print('END_STAGE',stage,round(time.monotonic()-t,2),flush=True)
    print('SUBSET_PASS' if r.only else ('LEDGER_PASS' if r.level=='ledger' else 'DIRECT_PASS'),r.level,r.only or stages,round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':main()
