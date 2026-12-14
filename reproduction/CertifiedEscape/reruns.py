"""Reconcile saved second-pass results with the primary ledgers. Re-execution is handled by verify.py."""
from integrity import ROOT,E,R,digest,sha,csvdata
from pathlib import Path
import json,re,sys,csv,io,zipfile
if not __debug__:raise RuntimeError('Assertions required')
def records(f,kind):
    return [s.split() for s in f.read_text().splitlines() if s.startswith(kind+' ')]
def one(f,kind):
    a=records(f,kind)
    assert len(a)==1,(f,kind,len(a))
    return a[0]
def shared_checks(file,tag,archive,folder,nodes):
    drivers=records(file,'SHARED_DRIVER')
    coverage=records(file,'SHARED_COVERAGE')
    waves=records(file,'WAVE')
    if not drivers:
        assert not waves and not coverage and not records(file,'CHECK_STORED_TRAVERSAL')
        assert not (E/'strict/results'/('capture-'+tag+'.json')).exists()
        return
    assert len(drivers)==len(coverage)==1 and len(waves)>0
    assert drivers[0][1]==digest(E/'replay/parallel_trees.py')
    import os,tempfile,importlib.util
    spec=importlib.util.spec_from_file_location('compare_trees',E/'replay/parallel_trees.py')
    aux=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(aux)
    old=Path.cwd()
    with tempfile.TemporaryDirectory(prefix='tree-input-') as name:
        try:
            os.chdir(name)
            for filename in ['dual.cpp','mp.h']:
                Path(filename).write_bytes(archive.read(folder+filename))
            aux.generate()
            assert drivers[0][2]==digest(Path('waves.cpp'))
        finally:os.chdir(old)
    rc=[json.loads(line) for line in archive.read(folder+'results/'+tag+'.roots').decode().splitlines() if line.startswith('[')]
    manifests=records(file,'CHECK_STORED_TRAVERSAL')
    receipt=E/'strict/results'/('capture-'+tag+'.json')
    assert len(manifests)==int(receipt.is_file())
    if manifests:
        assert manifests==[['CHECK_STORED_TRAVERSAL',tag,digest(receipt)]]
        raw=json.loads(receipt.read_text())
        assert raw['tag']==tag and raw['workers']==int(one(file,'REPLAY')[2])
        assert raw['driver']==drivers[0][1] and raw['compiled_source']==drivers[0][2]
        assert raw['capture']==digest(E/'replay/capture.py')
        assert raw['waves']==[' '.join(s) for s in waves] and 0<raw['started']<raw['finished']
        keys=[tag+'.net','dual.cpp','mp.h','curvature.h','neural.h','build.sh','grid.in']
        assert raw['inputs']=={f:sha(archive.read(folder+f)) for f in keys}
        expected=sorted([r[0],r[1],int(r[3].split()[3]),int(r[4].split('DOMINATED')[1].strip())] for r in rc)
        assert raw['trees']==expected
        assert [(a,b) for a,b,n,r in expected]==[divmod(i,4) for i in range(1440)]
        print('CAPTURE_MATCH',tag,len(expected),flush=True)
    shares=sum(int(r[-1].split('DOMINATED')[1].strip()) for r in rc)
    assert len(rc)==1440 and coverage[0][1:]==[tag,'1440',str(nodes),str(shares)]
    last=(0,0)
    for i,(_,a,b,c) in enumerate(waves):
        k,total,todo=map(int,(a,b,c))
        assert k>last[0] and total>last[1] and total+todo>=1440
        assert (total+todo)%2==0 and todo>=0
        if i<len(waves)-1:assert k==5*i+1 and todo>0
        else:assert total==nodes and todo==0 and (k==1 or 1<=k-last[0]<=5)
        last=(k,total)
    print('SHARED_RECORD_PASS',tag,nodes,k,flush=True)
def check(all_required=True):
    rows=csvdata((R/'case319-curve.csv').read_bytes())
    db={r['id']:r for r in rows}
    seals={r['id']:r for r in csvdata((R/'clearance-curve.csv').read_bytes())}
    timed={r['case']:r for r in csvdata((R/'timed.csv').read_bytes())}
    out=[];groups={}
    def add(group,name,num,weight,file):
        assert len(weight)==64 and num>0
        out.append((group,name,num,weight,file.relative_to(ROOT).as_posix()))
        n,m=groups.get(group,(0,0));groups[group]=(n+1,m+num)
    plain=R/'plain8.log'
    seen=set()
    for _,name,n,v in records(plain,'REPLAY'):
        r=db[name]
        assert name=='r0' or r['model']=='grid+8x8'
        assert (r['hjb_boxes'],r['ceiling_mm_s'])==(n,v) and r['network_sha256'] not in seen
        seen.add(r['network_sha256'])
        add('grid_or_width8',name,int(n),r['network_sha256'],plain)
    assert seen=={r['network_sha256'] for r in rows if r['model'] in ('grid','grid+8x8') and r['ceiling_mm_s']}
    assert one(plain,'PLAIN8_PASS')[1:]==['all','23','53703096'] and groups['grid_or_width8']==(23,53703096)
    raw=E/'plain12/results/direct-plain.log'
    ref=digest(E/'plain12/width12.zip')
    assert one(raw,'ARCHIVE')[1]==ref and one(raw,'PASS')[1:4]==['width12','32050020',ref]
    seen=set()
    for _,name,n in records(raw,'COMPLETE'):
        r=db[name]
        assert r['model']=='grid+12x12' and r['hjb_boxes']==n and name not in seen
        seen.add(name)
        add('width12',name,int(n),r['network_sha256'],raw)
    assert seen=={'b01','b03','b05','b07','b08'} and groups['width12']==(5,32050020)
    b10=E/'rawtrial'
    fresh=b10/'results/redo-b10.log'
    if all_required or fresh.exists():
        r=db['b10']
        assert one(fresh,'INPUTS')[1:]==[ref,r['network_sha256'],digest(b10/'normalized.cpp'),digest(b10/'recheck_b10.py')]
        assert one(fresh,'B10_REPLAY')[1:]==[r['network_sha256'],r['hjb_boxes'],r['ceiling_mm_s'],'1733792']
        cells=[list(map(int,l.split())) for l in (b10/'results/b10.cells').read_text().splitlines()]
        actual=[]
        for line in sorted(records(fresh,'ROW'),key=lambda s:int(s[1])):
            i,n,*counts=map(int,line[1:])
            assert n==sum(counts) and len(counts)==20
            actual.extend([[i,j,c,0] for j,c in enumerate(counts)])
        assert actual==cells and sum(c[2] for c in actual)==11615884
        add('width12','b10',11615884,r['network_sha256'],fresh)
    clock=R/'rerun-clock.log'
    assert one(clock,'LINEAGE_PASS')[1]=='28' and one(clock,'TIMED_PASS')[1]=='all'
    assert one(clock,'STRICT_TRACE_FLOOR_PASS')[1]=='1730022421727'
    assert one(clock,'FLIGHT_DIRECT_PASS')[1]=='1729775385283'
    assert one(clock,'SECANT_PASS')[1:3]==['83','104082'] and one(clock,'MASS_PASS')[1]=='all'
    seen=set()
    for _,name,n in records(clock,'DIRECT_PASS'):
        row=timed[name]
        assert row['hjb_boxes']==n and name not in seen
        seen.add(name)
        add('outward_clock',name,int(n),row['sha256'],clock)
    assert seen==set(timed) and groups['outward_clock']==(32,14870028)
    alltags=set(seals);seen=set()
    def strict(f):
        sections={}
        active=None
        for line in f.read_text().splitlines():
            if line.startswith('REPLAY '):
                words=line.split()
                assert len(words)==5 and active is None
                _,active,workers,src,coeff=words
                assert 1<=int(workers)<=64 and active in alltags and active not in sections
                sections[active]=(src,coeff,{})
            elif line.startswith('ROW '):
                assert active is not None
                _,row,n,ok,ts=line.split()
                table=sections[active][2]
                assert row.isdigit() and int(row) not in table and ok=='True' and int(n)>0
                table[int(row)]=int(n)
            elif line.startswith('FULL DIRECT CHECK '):
                assert active and line.split()[3]==active
                active=None
        assert active is None and len(sections)>0
        for v in records(f,'FULL DIRECT CHECK'):
            tag=v[3]
            assert tag in alltags and tag not in seen
            s=seals[tag];r=db[tag]
            assert v[4]==s['sha256']==r['network_sha256']
            assert v[5]==s['strict_boxes']==r['hjb_boxes']
            assert v[8]==s['strict_ceiling_mm_s']==r['ceiling_mm_s'] and v[9]==r['gap_um_s']
            assert 0<int(v[7])-int(v[6])<=2 and (int(v[7])+999999)//1000000==int(v[8])
            assert v[-2:]==['identical_counts','True']
            source,weight,counts=sections.pop(tag)
            assert weight==s['sha256'] and sorted(counts)==list(range(18)) and sum(counts.values())==int(v[5])
            prefix='clearance-'+tag
            name=E/'strict'/(prefix+'.zip')
            assert digest(name)==s['archive_sha256']
            with zipfile.ZipFile(name) as container:
                inner=container.read(prefix+'/premise.zip')
            assert sha(inner)==s['premise_sha256']
            folder='case319-'+tag+'/'
            with zipfile.ZipFile(io.BytesIO(inner)) as pack:
                shared_checks(f,tag,pack,folder,int(v[5]))
                assert source==sha(pack.read(folder+'dual.cpp'))
                assert weight==sha(pack.read(folder+tag+'.net'))
                details=pack.read(folder+'results/'+tag+'.expected').decode().split()
                assert details==v[3:-2]
                cells=pack.read(folder+'results/'+tag+'.cells').decode().splitlines()
            assert len(cells)==360
            tally=[0]*18
            for index,line in enumerate(cells):
                i,j,n,flag=map(int,line.split())
                assert (i,j)==divmod(index,20) and n>0 and flag==0
                tally[i]+=n
            assert tally==[counts[i] for i in range(18)]
            seal=records(f,'PASS')+records(f,'STRICT_DIRECT_PASS')
            assert len([x for x in seal if x[1:3]==[tag,s['archive_sha256']]])==1
            seen.add(tag)
            add('incoming',tag,int(v[5]),s['sha256'],f)
        assert not sections
    for f in sorted((E/'strict/results').glob('direct-c*.log')):strict(f)
    if (R/'rerun-strict.log').exists():strict(R/'rerun-strict.log')
    missing=alltags-seen
    plateau=R/'rerun-plateau.log'
    completed=set()
    if plateau.exists():
        for line in plateau.read_text().splitlines():
            if not line.startswith('RESTRICTED_PASS '):continue
            val=json.loads(line.split(' ',1)[1]);tag=val['tag']
            assert tag not in completed
            archived=E/'plateau/results'/(tag+'.remote')
            ref=json.loads(archived.read_text().splitlines()[-1].split(' ',1)[1])
            assert ref==val and val['hash']==db[tag]['network_sha256']
            assert sum(map(sum,val['cells']))==val['hjb']
            completed.add(tag);add('plateau',tag,val['hjb'],val['hash'],plateau)
    missing_plateau={'c09','c11'}-completed
    if all_required:
        assert not missing and not missing_plateau,(missing,missing_plateau)
    else:print('Not yet in these logs',sorted(missing),sorted(missing_plateau))
    s=io.StringIO()
    w=csv.writer(s,lineterminator='\n');w.writerow(['group','case','recomputed_HJB_nodes','weight_sha256','log'])
    w.writerows(sorted(out))
    if all_required:assert (R/'reruns.csv').read_bytes()==s.getvalue().encode()
    print('SECOND_PASS_COUNTS',groups,'sum',sum(v[1] for v in groups.values()),flush=True)
    return s.getvalue()
if __name__=='__main__':check()
