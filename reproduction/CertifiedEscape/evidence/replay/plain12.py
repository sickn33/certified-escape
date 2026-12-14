"""Re-run the unchanged raw MPFR executable in parallel, separated only by radial rows."""
import sys,os,zipfile,subprocess,hashlib,time,csv
from pathlib import Path
import concurrent.futures as cf
assert __debug__
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def recertify(path,digest,nworker,level):
    path=Path(path).resolve()
    assert path.name=='width12.zip' and sha(path)==digest and not Path(path.stem).exists()
    print('ARCHIVE',digest,time.time(),flush=True)
    with zipfile.ZipFile(path) as a:
        assert a.testzip() is None
        a.extractall('.')
    os.chdir('width12')
    sys.path.insert(0,str(Path.cwd()))
    def run(*cmd):subprocess.run(cmd,check=True)
    run('shasum','-a','256','-c','SHA256SUMS')
    run(sys.executable,'-u','baseline.py')
    run('sh','build.sh','jet')
    run(sys.executable,'-u','validate_improved.py')
    from proof import tests,wire,sharp
    tests()
    assert Path('grid.in').read_text().split()==wire().split()
    info=list(csv.reader(open('certified.csv')))[1:]
    assert [r[0] for r in info]==['b01','b03','b05','b07','b08']
    assert 1<=nworker<=64
    jobs=[];data={};found={}
    for record in info[::-1]:
        tag,h,total=record[:3];found[tag]={}
        assert h==sha(tag+'.net') and len(Path(tag+'.net').read_text().split())==217
        t=sharp(tag)
        assert [*t,1000*t[-1]-1729775385]==list(map(int,record[3:]))
        cells=[list(map(int,s.split())) for s in Path('results/'+tag+'.cells').read_text().splitlines()]
        assert len(cells)==360 and all(cell[:2]==list(divmod(k,20)) for k,cell in enumerate(cells))
        assert sum(c[2] for c in cells)==int(total) and not any(c[3] for c in cells)
        data[tag]=cells
        jobs.extend([(tag,i,sum(c[2] for c in cells if c[0]==i)) for i in range(18)])
        print('TRACE',tag,h,*t,flush=True)
    if level=="ledger":
        print("PLAIN12_LEDGER_PASS",digest,flush=True)
        return
    if level=="final":
        jobs=[q for q in jobs if q[0]=='b08']
        info=[x for x in info if x[0]=='b08']
    def row(arg):
        tag,i,expected=arg
        p=subprocess.run(['./jet',str(i),str(i+1),tag+'.net','1'],input=wire(),text=True,capture_output=True,env=dict(os.environ,TRACE='1'))
        t=p.stdout.split()
        assert p.returncode==0 and t[:3]==['TOTAL',str(i),str(i+1)] and len(t)==5 and int(t[3])>0 and t[4]=='0',(p.returncode,t,p.stderr[-500:])
        sub=[list(map(int,line.split())) for line in p.stderr.splitlines()]
        assert len(sub)==20 and all(c[:2]==[i,j] and c[2]>0 and c[3]==0 for j,c in enumerate(sub))
        assert sum(c[2] for c in sub)==int(t[3]) and sub==data[tag][20*i:20*i+20]
        return tag,i,int(t[3])
    print("BEGIN",nworker,len(jobs),time.time(),flush=True)
    with cf.ThreadPoolExecutor(nworker) as pool:
        for fut in cf.as_completed([pool.submit(row,job) for job in sorted(jobs,key=lambda v:-v[2])]):
            tag,i,n=fut.result()
            assert i not in found[tag]
            found[tag][i]=n
            print("ROW",tag,i,n,time.time(),flush=True)
            if len(found[tag])==18:print("COMPLETE",tag,sum(found[tag].values()),flush=True)
    for tag,h,total,*_ in info:
        assert sha(tag+'.net')==h and sorted(found[tag])==list(range(18)) and sum(found[tag].values())==int(total)
    print("PASS width12",sum(sum(a.values()) for a in found.values()),digest,time.time(),flush=True)
if __name__=='__main__':
    a,b,c,d=sys.argv[1:]
    assert d in ("ledger","final","all")
    recertify(a,b,int(c),d)
