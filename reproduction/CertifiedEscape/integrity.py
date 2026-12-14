"""Link every reported speed to its actual coefficients and check the package manifests."""
import csv,hashlib,io,json,sys,zipfile,math
from pathlib import Path,PurePosixPath
if not __debug__:raise RuntimeError('Assertions required')
ROOT=Path(__file__).resolve().parent
E=ROOT/'evidence'
R=ROOT/'results'
def sha(blob):return hashlib.sha256(blob).hexdigest()
def digest(file):
    with open(file,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def names(manifest):
    for line in manifest.decode().splitlines():
        h,s=line.split('  ',1)
        p=PurePosixPath(s)
        assert not p.is_absolute() and all(a not in ('','.','..') for a in s.split('/'))
        assert len(h)==64 and all(t in '0123456789abcdef' for t in h)
        yield s,h
def files():
    src=ROOT/'SHA256SUMS'
    seen=set()
    for name,h in names(src.read_bytes()):
        file=ROOT/name
        assert name not in seen and file.is_file() and not file.is_symlink() and digest(file)==h,name
        seen.add(name)
    assert {'paper.pdf','paper.tex','tables.py','charts.py','integrity.py','verify.py','values.tex','results/nodes.json'}<=seen
    assert {s.relative_to(ROOT).as_posix() for s in ROOT.rglob('*') if s.is_file() and s.suffix in ('.net','.zip','.cpp','.h','.py','.tex','.gz','.json','.csv') and not set(s.relative_to(ROOT).parts).intersection({'tmp','__pycache__'})}<=seen
    print('MANIFEST',len(seen),digest(src),flush=True)
def archive(data,folder):
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        prefix=folder+'/'
        assert z.testzip() is None
        seen={prefix+'SHA256SUMS'};obj={}
        for s,h in names(z.read(prefix+'SHA256SUMS')):
            assert prefix+s not in seen
            blob=z.read(prefix+s);assert sha(blob)==h,s
            seen.add(prefix+s);obj[s]=blob
        assert sorted(seen)==sorted(z.namelist())
    return obj
def csvdata(data):return list(csv.DictReader(io.StringIO(data.decode())))
def index():
    rows=csvdata((R/'case319-curve.csv').read_bytes())
    main={row['id']:row for row in rows}
    assert len(main)==len(rows)
    grid=(E/'plain8/best.json').read_bytes()
    target=(E/'witness/improved.json').read_bytes()
    assert sha(grid)=='3ee48af8a2be0b887d118162129c6c21f06d72299cb1989dcdcfd2d15eb24aa9'
    for k in ('affine','plateau','four','secant','entry'):assert (E/k/'best.json').read_bytes()==grid
    for k in ('affine','plateau','hinge','masswall','secant','layers','cascade'):assert (E/k/'improved.json').read_bytes()==target
    verified=set()
    def match(r,blob):
        m=main[r['id']]
        assert m['network_sha256']==sha(blob)==r['sha256']
        assert all(m[key]==r[key] for key in ('ceiling_mm_s','gap_um_s','hjb_boxes'))
        assert r['id'] not in verified
        verified.add(r['id'])
    for row in csvdata((E/'plain8/curve.csv').read_bytes()):
        tag=row['checkpoint'];r=main[tag]
        assert row['sha256']==r['network_sha256']==digest(E/'plain8'/(tag+'.net'))
        assert row['sharp_mm_s']==r['ceiling_mm_s'] and row['hjb_boxes']==r['hjb_boxes'] and row['state']==r['decision']
        verified.add(tag)
    raw=E/'plain12/width12.zip'
    assert digest(raw)==Path(str(raw)+'.sha256').read_text().split()[0]
    b=archive(raw.read_bytes(),'width12')
    assert b['best.json']==grid and b['improved.json']==target
    for r in csvdata(b['certified.csv']):match(r,b[r['id']+'.net'])
    extra=E/'rawtrial'
    trial=json.loads((extra/'results/b10.json').read_text())
    match(trial,(extra/'b10.net').read_bytes())
    assert trial['id']=='b10' and trial['ceiling_mm_s']=='1734106' and trial['normalized_mm_s']=='1733792'
    assert trial['hjb_boxes']=='11615884' and main['b10']['decision']=='strict margin'
    assert (extra/'results/b10.normal').read_text().split()[-1]==trial['normalized_mm_s']
    assert (extra/'results/b10.sharp').read_text().split()[-1]==trial['ceiling_mm_s']
    with zipfile.ZipFile(extra/'discovery.zip') as z:
        assert z.testzip() is None and z.read('b08.net')==b['b08.net']
        assert z.read('best.json')==grid
    for tag in ('b02','b04','b06','b09'):
        assert main[tag]['network_sha256']==sha(b[tag+'.net']) and not main[tag]['ceiling_mm_s']
        assert b[tag+'.counter'] and b'WITNESS ' in b['results/'+tag+'.margin']
        verified.add(tag)
    lineage={}
    def discover(tag,program,source,log):
        # Check the lineage of an actual discovery archive without importing the trainer.
        import ast
        assert tag not in lineage and b'Tesla T4' in log
        with zipfile.ZipFile(io.BytesIO(source)) as z:
            assert z.testzip() is None and len(z.namelist())==len(set(z.namelist()))
            parent,=[w[:-4] for w in z.namelist() if w.endswith('.net')]
            assert main[parent]['ceiling_mm_s'] and list(main).index(parent)<list(main).index(tag)
            assert sha(z.read(parent+'.net'))==main[parent]['network_sha256']
            assert z.read('best.json')==grid
            cuts={w for w in z.namelist() if w.endswith('.counter')}
            assert {'b04.counter','b06.counter'}<=cuts
            for cut in cuts:
                basis=b[cut] if cut.startswith('b') else (E/'rejected'/cut[:3]/cut).read_bytes()
                assert z.read(cut)==basis
            tree=ast.parse(program.decode())
            calls=[n for n in ast.walk(tree) if isinstance(n,ast.Call)]
            commands=[n.args[0] for n in calls if n.args and isinstance(n.args[0],ast.List)]
            trials=[v.elts[1:] for v in commands if len(v.elts)>=5 and
                    any(isinstance(x,ast.Constant) and x.value=='descent.py' for x in v.elts)]
            args,=trials
            assert [v.value for v in args[:4]]==['-u','descent.py',parent,tag]
            assert any(len(n.args)==2 and all(isinstance(u,ast.Constant) for u in n.args)
                       and [u.value for u in n.args]==[tag+'.py','descent.py'] for n in calls)
            sampler=z.read('model.py').split(b'def batch')[1].split(b'def field')[0]
            assert sha(sampler)=='1a759b62d3a81ef8e08b09cb54536482525fbe8d337dda209b62d1672e417df9'
            code=z.read(tag+'.py')
            assert b'field(batch(12288))' in code
            if tag=='c17':
                # The deep-inlet trial extended its fixed pool. Its larger
                # draw still reserves all six leading strata of the sampler.
                assert sha(code)=='fe2b3c5f102e2c5df26d782700e49553cc47dd9d6da468e80a56d09a4a6faa3e'
                assert b'field(batch(159744)[:39936])' in code
                assert b'assert 4*(39936+3072)>=len(L)+4*96' in code
                assert 159744//4==39936 and (39936+12288//4)//6==7168
            else:
                assert b'field(batch(122880)[:30720])' in code or b'field(batch(98304)[:24576])' in code
            if tag in ('c18','c19','c20','c21','c22','c23'):
                assert b'assert 4*(30720+3072)>=len(L)+4*96' in code
            lineage[tag]=(parent,tuple(sorted(cuts)))


    for tag,r in main.items():
        if not tag.startswith('c') or r['ceiling_mm_s']:continue
        if tag=='c23':
            assert r['decision']=='identical to c18'
            origin=main['c18']
            d=E/'duplicates/c23'
            discover(tag,(d/'discovery.py').read_bytes(),(d/'discovery.zip').read_bytes(),(d/'results/c23.train').read_bytes())
            same=(d/'c23.net').read_bytes()
            assert r['network_sha256']==sha(same)==origin['network_sha256']
            assert r['hjb_boxes']==r['gap_um_s']==''
            with zipfile.ZipFile(d/'discovery.zip') as z:
                assert z.testzip() is None and z.read('c18.net')==same
                assert z.read('best.json')==grid
                for earlier in ('c19','c20'):
                    fn=earlier+'.counter'
                    assert z.read(fn)==(E/'rejected'/earlier/fn).read_bytes()
            with zipfile.ZipFile(d/'output.zip') as z:
                assert z.testzip() is None and z.read('c23.net')==same
                assert z.read('down.log')==(d/'results/c23.train').read_bytes()
            verified.add(tag)
            continue
        assert r['decision']=='rejected by MPFR point'
        d=E/'rejected'/tag
        discover(tag,(d/'discovery.py').read_bytes(),(d/'discovery.zip').read_bytes(),(d/'results'/(tag+'.train')).read_bytes())
        assert r['network_sha256']==digest(d/(tag+'.net'))
        assert (d/'best.json').read_bytes()==grid
        assert (d/'grid.in').read_bytes()==(E/'mission/grid.in').read_bytes()
        assert 'WITNESS ' in (d/'results'/(tag+'.margin')).read_text()
        with zipfile.ZipFile(d/'discovery.zip') as z:
            assert z.testzip() is None and z.read('best.json')==grid
        verified.add(tag)
    boxes=json.loads((R/'nodes.json').read_text())
    deadlines=json.loads((R/'mission.json').read_text())
    assert deadlines and set(deadlines)<=set(boxes)
    assert set(f.stem for f in (E/'mission').glob('*.net'))==set(deadlines)
    checked_times=set()
    local=json.loads((R/'tent.json').read_text())
    assert local and set(local)<=set(deadlines)
    assert set(f.stem for f in (E/'localgain').glob('*.net'))==set(local)
    for name in ('best.json','grid.in','mp.h','build.sh','neural.h','check.cpp','gain.h','curvature.h'):
        assert (E/'localgain'/name).read_bytes()==(E/'mission'/name).read_bytes()
    for tag,record in local.items():
        assert record==json.loads((E/'localgain/results'/(tag+'.json')).read_text())
        assert digest(E/'localgain'/(tag+'.net'))==record['sha256']==deadlines[tag]['sha256']
        assert record['tag']==tag
    lifts=json.loads((R/'offset.json').read_text())
    assert lifts and set(lifts)<=set(local)
    assert set(f.stem for f in (E/'masslift').glob('*.net'))==set(lifts)
    for name in ('best.json','grid.in','mp.h','build.sh','neural.h','gain.h','curvature.h','section.cpp','tent.cpp','integer_tent.py'):
        assert (E/'localgain'/name).read_bytes()==(E/'masslift'/name).read_bytes(),name
    checked_offsets=set()
    for row in csvdata((R/'clearance-curve.csv').read_bytes()):
        tag=row['id'];f='clearance-'+tag;file=E/'strict'/(f+'.zip')
        assert digest(file)==row['archive_sha256']==Path(str(file)+'.sha256').read_text().split()[0]
        outer=archive(file.read_bytes(),f)
        assert outer['best.json']==grid and sha(outer['premise.zip'])==row['premise_sha256']
        inner=archive(outer['premise.zip'],'case319-'+tag)
        discover(tag,inner['discovery.py'],inner['discovery.zip'],inner['results/'+tag+'.train'])
        assert inner['best.json']==grid and inner['improved.json']==target
        if 'k3.json' in inner:assert inner['k3.json']==(E/'affine/k3.json').read_bytes()
        if 'sharper.json' in inner:assert inner['sharper.json']==(E/'affine/sharper.json').read_bytes()
        detail,=csvdata(inner['certified.csv'])
        assert detail['id']==tag and inner[tag+'.net']==outer[tag+'.net']
        assert row['strict_ceiling_mm_s']==detail['ceiling_mm_s'] and row['strict_boxes']==detail['hjb_boxes']
        match(detail,outer[tag+'.net'])
        if tag in lifts:
            record=lifts[tag]
            assert 'k3.json' in inner and 'COMPACT.md' in inner
            assert inner['dual.cpp']==(E/'masslift'/('dual-'+tag+'.cpp')).read_bytes()
            assert record==json.loads((E/'masslift/results'/(tag+'.json')).read_text())
            assert digest(E/'masslift'/(tag+'.net'))==record['sha256']==local[tag]['sha256']
            assert record['tag']==tag and 0<record['offset_ppm']<=250
            checked_offsets.add(tag)
        if tag in deadlines:
            for name in ('best.json','grid.in','mp.h','build.sh','neural.h','check.cpp','gain.h','curvature.h',tag+'.net'):
                assert (E/'mission'/name).read_bytes()==outer[name],(tag,name)
            r=deadlines[tag]
            assert r['tag']==tag and r['sha256']==sha(outer[tag+'.net'])
            assert r==json.loads((E/'mission/results'/(tag+'.time')).read_text())
            checked_times.add(tag)
        d=json.loads(outer['clearance.json'])
        for k,v in row.items():
            if k!='archive_sha256':assert str(d[k])==v,(k,v)
        if tag in boxes:
            roots=inner['results/'+tag+'.roots'].decode().splitlines()
            ls=[json.loads(s) for s in roots if s.startswith('[')]
            assert sorted((c[0],c[1]) for c in ls)==[(k,j) for k in range(360) for j in range(4)]
            assert all(c[2]==0 and c[3].split()[:3]==['TOTAL','0','18'] and c[3].split()[-1]=='0' for c in ls)
            got={'nodes':sum(int(c[3].split()[3]) for c in ls),'roots':len(ls),'implied':sum(int(c[4].split('DOMINATED')[1].strip()) for c in ls)}
            assert got==boxes[tag] and got['nodes']==int(row['strict_boxes'])
        anchor=E/'plateau'/(tag+'.net')
        if anchor.exists():
            assert anchor.read_bytes()==outer[tag+'.net']
            for name in ('mp.h','dual.cpp','shape.cpp','normalized.cpp','neural.h','guardproof.py','angularproof.py'):
                assert (E/'plateau'/name).read_bytes()==inner[name]
    assert checked_offsets==set(lifts)
    assert set(lineage)=={k for k in main if k.startswith('c')}
    print('DISCOVERY_INPUTS_PASS',len(lineage),sum(len(d[1]) for d in lineage.values()),flush=True)
    bands=json.loads((R/'bands.json').read_text())
    assert bands and set(bands)<=set(lifts)
    f=E/'frontier'
    assert set(p.stem for p in f.glob('*.net'))==set(bands)==set(p.stem for p in f.glob('*.patch'))
    for name in ('best.json','grid.in','mp.h','build.sh','neural.h','curvature.h','check.cpp','integer_tent.py'):
        assert (f/name).read_bytes()==(E/'localgain'/name).read_bytes(),name
    for name,b in bands.items():
        assert name==b['tag'] and digest(f/(name+'.net'))==b['sha256']==lifts[name]['sha256']
        assert b['transport_ppm']==lifts[name]['offset_ppm'] and b['upper_parameter_ppm']==4451
        assert digest(f/'family.json')==b['dataset'] and digest(f/(name+'.patch'))==b['patch_sha256']
        assert b==json.loads((f/'results'/(name+'.band')).read_text())
    assert checked_times==set(deadlines)
    windows=csvdata((R/'continuum.csv').read_bytes())
    assert (R/'continuum.csv').read_bytes()==(E/'window/results/continuum.csv').read_bytes()
    timebase={row['case']:row for row in csvdata((R/'timed.csv').read_bytes())}
    assert int(timebase['p05']['shifted_mm_s'])==817000
    assert len(windows)==28
    for j,w in enumerate(windows,20):
        base='p08' if j<32 else 'p10' if j<40 else 'p12'
        assert (w['base_graph'],w['cap_mm_s'])==(base,'410')
        assert (w['first_1_400'],w['last_1_400'])==(str(j),str(j+1))
        assert w['base_sha256']==timebase[base]['sha256']==digest(E/'window'/(base+'.net'))
        assert w['graph_sha256']==digest(E/'window/chosen'/(str(j)+'.coef'))
    assert set(main)==verified,sorted(set(main)^verified)
    assert (E/'four/results/cases.csv').read_bytes()==(R/'timed.csv').read_bytes()
    assert (E/'hinge/results/hinges.csv').read_bytes()==(R/'hinges.csv').read_bytes()
    assert (E/'plateau/results/c09.slope.csv').read_bytes()==(R/'slope.csv').read_bytes()
    assert (E/'witness/results/verification.json').read_bytes()==(R/'flight.json').read_bytes()
    assert (E/'masswall/results/floor.json').read_bytes()==(R/'fixed.json').read_bytes()
    print('LEDGERS_LINKED',len(rows),sum(bool(r['ceiling_mm_s']) for r in rows),flush=True)
if __name__=='__main__':files();index()
