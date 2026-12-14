"""Replay B10 on the unmodified B-series implementation and check both reporting rules."""
import sys,os,zipfile,subprocess,hashlib,time,csv,math,shutil,json
from pathlib import Path
import concurrent.futures as cf
if not __debug__:raise RuntimeError('Assertions required')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def recertify(path,extra,nworker,level):
    path=Path(path).resolve();extra=Path(extra).resolve()
    assert path.name=='width12.zip' and not Path(path.stem).exists() and 1<=nworker<=32
    assert level in ('ledger','direct','independent')
    tag='b10';weight=sha(extra/'b10.net')
    print('INPUTS',sha(path),weight,sha(extra/'normalized.cpp'),sha(extra/'recheck_b10.py'),flush=True)
    with zipfile.ZipFile(path) as a:
        assert a.testzip() is None
        a.extractall('.')
    os.chdir('width12')
    sys.path.insert(0,str(Path.cwd()))
    def run(*cmd):subprocess.run(cmd,check=True)
    run('shasum','-a','256','-c','SHA256SUMS')
    for f in ('b10.net','normalized.cpp','amplitude.py'):
        assert not Path(f).exists()
        shutil.copyfile(extra/f,f)
    for c in ('jet','sharp','normalized'):run('sh','build.sh',c)
    from proof import tests,wire,sharp,invoke,R0,RSOI,MU,Q
    tests()
    assert Path('grid.in').read_text().split()==wire().split()
    assert Q(711,100000)<R0/RSOI<Q(712,100000)
    def section(tag,expected=None):
        def bounds(u,l):
            a=math.isqrt(int(Q(float(l))*MU/RSOI*10**24))
            b=math.isqrt(int(Q(float(u))*MU/RSOI*10**24))+1
            assert 0<b-a<=2
            return (a,b,(b+999999)//1000000)
        m,b,u,l=invoke(['./normalized',tag+'.net']).split()
        assert int(b)==960 and float(m)>0
        allm=sharp(tag);dry=bounds(u,l)
        for key,row in [('normal',dry),('sharp',allm)]:
            if expected:assert [tag,*map(str,row)]==(extra/'results'/(tag+'.'+key)).read_text().split()
        print('SECTIONS',tag,*allm,*dry,flush=True)
        return allm,dry
    A,D=section('b08')
    U,V=section(tag,True)
    assert V[2]<D[2]<=A[2]<U[2]
    cube=subprocess.check_output([sys.executable,'amplitude.py','b08.net','b10.net'],text=True)
    assert cube==(extra/'results/rawcube.txt').read_text()
    print(cube.strip(),flush=True)
    cells={}
    if level!='independent':
        log=[json.loads(line) for line in (extra/'results/b10.roots').read_text().splitlines()]
        info=log[0]
        for f in 'check.cpp mp.h neural.h curvature.h grid.in build.sh cloud_worker.py b10.net'.split():assert sha(f)==info[f]
        assert len(log)==1442 and info['time']<log[-1]['finished']
        seen=set()
        for k,r,rc,out,err in log[1:-1]:
            assert 0<=k<360 and r in range(4) and rc==0 and (k,r) not in seen
            seen.add((k,r))
            i,j,count,bad=map(int,err.split())
            assert (i,j)==divmod(k,20) and bad==0 and count>0 and count%2==1
            assert out.split()==['TOTAL','0','18',str(count),'0']
            cells[k]=cells.get(k,0)+count
        assert len(seen)==1440 and len(cells)==360
        assert [[*divmod(i,20),cells[i],0] for i in range(360)]==[list(map(int,l.split())) for l in (extra/'results/b10.cells').read_text().splitlines()]
        print('B10_LEDGER',weight,sum(cells.values()),flush=True)
        if level=='ledger':return
    def row(i):
        p=subprocess.run(['./jet',str(i),str(i+1),'b10.net','1'],input=wire(),text=True,capture_output=True,env=dict(os.environ,TRACE='1'))
        t=p.stdout.split()
        assert p.returncode==0 and t[:3]==['TOTAL',str(i),str(i+1)] and len(t)==5 and int(t[3])>0 and t[4]=='0',(p.returncode,t,p.stderr[-500:])
        sub=[list(map(int,line.split())) for line in p.stderr.splitlines()]
        assert len(sub)==20 and all(c[:2]==[i,j] and c[2]>0 and c[3]==0 for j,c in enumerate(sub))
        assert sum(c[2] for c in sub)==int(t[3])
        return i,[c[2] for c in sub]
    actual={}
    with cf.ThreadPoolExecutor(nworker) as pool:
        jobs=[pool.submit(row,i) for i in [5,6,8,7,17,9,10,12,11,13,4,14,15,16,3,2,1,0]]
        for fut in cf.as_completed(jobs):
            i,sub=fut.result()
            assert i not in actual
            actual[i]=sub
            print('ROW',i,sum(sub),*sub,flush=True)
    a=[c for i in range(18) for c in actual[i]]
    if cells:assert a==[cells[i] for i in range(360)]
    assert sha('b10.net')==weight
    print('B10_REPLAY',weight,sum(a),U[-1],V[-1],flush=True)
if __name__=='__main__':recertify(sys.argv[1],sys.argv[2],int(sys.argv[3]),sys.argv[4])
