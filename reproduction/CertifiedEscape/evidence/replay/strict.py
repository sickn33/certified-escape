"""Recompute the undivided C++ verifier with one job per radial row."""
import sys,os,zipfile,subprocess,hashlib,time,json
import concurrent.futures as cf
from pathlib import Path
if not __debug__:raise RuntimeError('Assertions required')
def check_cells(cells,total,reference=None):
    # Each cell has four non-empty binary trees. A split adds two nodes.
    assert len(cells)==360 and all(
        len(c)==4 and tuple(c[:2])==divmod(k,20) and
        all(type(v) is int for v in c) and c[2]>=4 and c[2]%2==0 and c[3]==0
        for k,c in enumerate(cells))
    assert sum(c[2] for c in cells)==total
    if reference is not None:assert cells==reference,'Cellwise replay differs'
def negative_cells(cells,total):
    # Moving two visits from one tree group to another keeps the total intact.
    a,b=sorted(range(len(cells)),key=lambda i:cells[i][2])[::len(cells)-1]
    assert cells[b][2]>=6
    moved=[r.copy() for r in cells]
    moved[b][2]-=2
    moved[a][2]+=2
    check_cells(moved,total)
    failed=[r.copy() for r in cells]
    failed[b][3]=1
    for table,n in ((moved,total),(cells[1:],total),(cells[::-1],total),
                    (failed,total),(cells,total+2)):
        try:check_cells(table,n,cells)
        except AssertionError:continue
        raise AssertionError('Modified differential count accepted')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def recertify(tag,workers,live,shared=None):
    from certify import tests,verify,negative,normal,sharp,wire,DIGEST
    tests();verify()
    assert Path('grid.in').read_text().split()==wire().split()
    assert sha('best.json')==DIGEST
    h=sha(tag+'.net')
    negative(tag)
    if tag in ('c18','c22'):
        from fractions import Fraction as Q
        a=subprocess.run(['./dual','0','18',tag+'.net','1',tag+'.outside'],input=wire(),
                         env=dict(os.environ,LOGCAP='1'),text=True,capture_output=True)
        words=a.stdout.split()
        assert a.returncode==3 and len(words)==6 and words[:2]==['STATE','1'] and words[4:]==['PROBES','1']
        assert Q(69 if tag=='c18' else 66,100)<Q(words[2])<=Q(words[3])
        print(tag.upper()+'_UNRESTRICTED_RESIDUAL',words[2],words[3],flush=True)
    lower,upper,mm=normal(tag)
    raw=sharp(tag)
    assert mm<=raw[2]
    base='results/'+tag
    expected=Path(base+'.expected').read_text().split()
    cells=[list(map(int,s.split())) for s in Path(base+'.cells').read_text().splitlines()]
    check_cells(cells,int(expected[2]))
    negative_cells(cells,int(expected[2]))
    print("COUNT_CONTROLS",tag,5,flush=True)
    weights=[sum(cell[2] for cell in cells if cell[0]==i) for i in range(18)]
    def row(i):
        p=subprocess.run(['./dual',str(i),str(i+1),tag+'.net','1'],input=wire(),text=True,capture_output=True,env=dict(os.environ,TRACE='1',COUNTCAP='1'))
        t=p.stdout.split()
        assert p.returncode==0 and t[:3]==['TOTAL',str(i),str(i+1)] and len(t)==5 and int(t[3])>0 and t[4]=='0',(p.returncode,t,p.stderr[-500:])
        sub=[list(map(int,line.split())) for line in p.stderr.splitlines() if not line.startswith("DOMINATED")]
        assert len(sub)==20 and all(c[:2]==[i,j] and c[2]>0 and c[3]==0 for j,c in enumerate(sub))
        assert sum(c[2] for c in sub)==int(t[3])
        return i,sub
    assert int(expected[2])==sum(weights)
    assert expected[:2]==[tag,h] and list(map(int,expected[3:]))==[lower,upper,mm,mm*1000-1729775385,raw[2]]
    if not live:
        print("LEDGER_ONLY",tag,sum(weights),mm,flush=True)
        return
    actual={}
    print('REPLAY',tag,workers,sha('dual.cpp'),h,flush=True)
    if shared is not None:
        candidates=shared(tag,workers)
        assert candidates==cells
        for i in range(18):
            sub=candidates[20*i:20*i+20]
            actual[i]=sub
            print('ROW',i,sum(c[2] for c in sub),sub==cells[20*i:20*i+20],time.time(),flush=True)
    else:
        with cf.ThreadPoolExecutor(workers) as pool:
            for fut in cf.as_completed([pool.submit(row,i) for i in sorted(range(18),key=lambda j:-weights[j])]):
                i,sub=fut.result()
                assert i not in actual
                actual[i]=sub
                print('ROW',i,sum(c[2] for c in sub),sub==cells[20*i:20*i+20],time.time(),flush=True)
    flat=[c for i in range(18) for c in actual[i]]
    assert sorted(actual)==list(range(18)) and len(flat)==360
    assert sha(tag+'.net')==h and Path('grid.in').read_text().split()==wire().split()
    observed=list(map(str,[tag,h,sum(c[2] for c in flat),lower,upper,mm,mm*1000-1729775385,raw[2]]))
    check_cells(flat,int(expected[2]),cells)
    assert observed==expected
    print('FULL DIRECT CHECK',*observed,'identical_counts',flat==cells,flush=True)
def go(path,digest,workers,live,shared=None):
    path=Path(path).resolve()
    assert sha(path)==digest and path.stem.startswith('clearance-')
    assert not Path(path.stem).exists()
    print('Archive',path.name,digest,time.time(),flush=True)
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        z.extractall('.')
    os.chdir(path.stem)
    def run(*cmd):subprocess.run(cmd,check=True)
    run('shasum','-a','256','-c','SHA256SUMS')
    run(sys.executable,'attach.py','extract')
    tag=Path('tag.txt').read_text().strip()
    os.chdir('case319-'+tag)
    run('shasum','-a','256','-c','SHA256SUMS')
    for exe in ['shape','jet','dual','sharp','normalized']:
        if Path(exe+'.cpp').exists():run('sh','build.sh',exe)
    for check in ['audit_angular','guardproof','validate_improved','integer_orbit','test_trace']:
        if Path(check+'.py').exists():run(sys.executable,check+'.py')
    if Path('replay_reference.py').exists():run(sys.executable,'replay_reference.py','.')
    for check in ['transcript','integer_trace']:
        if Path(check+'.py').exists():run(sys.executable,check+'.py','.',tag)
    sys.path.insert(0,str(Path.cwd()))
    recertify(tag,workers,live,shared)
    os.chdir('..')
    for name in ['wedge','exit_bound']:run('sh','build.sh',name)
    run(sys.executable,'attach.py','check')
    import shutil
    shutil.copyfile(Path(__file__).resolve().with_name("controls.py"),"controls.py")
    run(sys.executable,"controls.py",tag)
    assert sha(path)==digest
    print('STRICT_DIRECT_PASS' if live else 'STRICT_LEDGER_PASS',tag,digest,time.time())
if __name__=='__main__':
    a,b,c,d=sys.argv[1:]
    assert d in ("ledger","direct") and 1<=int(c)<=64
    go(a,b,int(c),d=="direct")
