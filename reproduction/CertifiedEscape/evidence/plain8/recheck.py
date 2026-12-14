"""Recompute R0 and the unguarded 8-by-8 data from the original coefficients."""
from trace_replay import *
from concurrent.futures import ThreadPoolExecutor,as_completed
import argparse,os,json
if not __debug__:raise RuntimeError('Assertions required')
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def control():
    for name in ('check','jet','sharp','trace'):subprocess.run(['sh','build.sh',name],check=True)
    subprocess.run([sys.executable,'negative.py'],check=True)
    d=json.loads(Path('best.json').read_text())
    X,Z=[list(map(Q,d[k])) for k in ('x','z')]
    assert 0<X[0]<Q('6378.137')/RSOI<R0/RSOI<1<X[-1] and Z[0]==-1 and Z[-1]==1 and Z[10]==0
    assert all(a<b for row in [X,Z] for a,b in zip(row,row[1:]))
    assert Q(3228,2028)>1+Q(d['span'])
    assert len(X)==19 and len(Z)==21 and Q('.1')<=Q(d['span'])<=Q('.100001')
    assert all(len(d[k])==37 and all(len(r)==41 for r in d[k]) for k in ('U','H'))
    assert len(Path('r0.net').read_text().split())==113 and not any(map(float,Path('r0.net').read_text().split()[104:]))
    val=Q('0.9374204')
    j=next(i for i in range(20) if Z[i]<=val<Z[i+1])
    v=evaluate([list(map(Q,r)) for r in d['U']],17,j,(1-X[17])/(X[18]-X[17]),(val-Z[j])/(Z[j+1]-Z[j]))
    assert math.isqrt(int(v*MU/RSOI*10**18))==1735460050
    up=max(terminal_upper([list(map(Q,r)) for r in d[k]],X,Z) for k in ('U','H'))
    assert math.isqrt(int(up*MU/RSOI*10**12))+1==1735461
    print('GRID_RATIONAL_PASS',1735461,1735460050,flush=True)
def main(mode,jobs):
    control()
    verified={};rows={}
    for row in csv.DictReader(open('curve.csv')):
        t=row['checkpoint'];h=row['sha256']
        assert digest(t+'.net')==h and t not in rows
        rows[t]=row
        if not row['upper_mm_s']:continue
        if h in verified:
            assert all(verified[h][k]==row[k] for k in ('trace_lower_nm_s','trace_upper_nm_s','sharp_mm_s','hjb_boxes'))
            continue
        verified[h]=row
        assert list(sharp(t))==[int(row[k]) for k in ('trace_lower_nm_s','trace_upper_nm_s','sharp_mm_s')]
        margin,b,hi=invoke(['./trace',t+'.net']).split()
        assert float(margin)>0 and int(b)==int(row['terminal_boxes'])
        if t!='r0':assert math.isqrt(int(Q(float(hi))*MU/RSOI*10**12))+1==int(row['upper_mm_s'])
        path=Path('results/'+t+'.log')
        if t=='r0':
            seed=[line.split() for line in Path('results/remote.log').read_text().splitlines() if line.startswith('r0 '+h+' ')]
            assert seed and seed[0][2:]==['1735461','609244','640','144','0']
        else:
            start=total=0
            for line in path.read_text().splitlines():
                st,x,y,n,bad=line.split()
                assert st=='TOTAL' and int(x)==start and start<int(y)<=18 and int(n)>0 and bad=='0'
                start=int(y);total+=int(n)
            assert start==18 and total==int(row['hjb_boxes'])
        print('TRACE',t,row['sharp_mm_s'],row['hjb_boxes'],h,flush=True)
    wanted={'ledger':[],'seed':['r0'],'final':['r0','a30'],'all':[r['checkpoint'] for r in verified.values()]}[mode]
    wiretext=wire()
    def one(t,i):
        cmd='./jet' if t[0]=='a' and int(t[1:])>=7 else './check'
        r=subprocess.run([cmd,str(i),str(i+1),t+'.net',str(int(t!='r0'))],input=wiretext,text=True,capture_output=True,env=dict(os.environ,TRACE='1'))
        a=r.stdout.split()
        assert r.returncode==0 and len(a)==5 and a[:3]==['TOTAL',str(i),str(i+1)] and a[4]=='0',(t,i,a,r.stderr[-250:])
        cells=[list(map(int,s.split())) for s in r.stderr.splitlines()]
        assert len(cells)==20 and all(c[:2]==[i,j] and len(c)==4 and c[2]>0 and c[3]==0 for j,c in enumerate(cells))
        assert sum(c[2] for c in cells)==int(a[3])
        if t=='a30':assert cells==[list(map(int,s.split())) for s in Path('results/a30.cells').read_text().splitlines()[20*i:20*i+20]]
        return t,i,int(a[3])
    table={t:{} for t in wanted}
    tasks=[(t,i) for t in sorted(wanted,key=lambda t:-int(rows[t]['hjb_boxes'])) for i in (6,5,7,8,4,9,10,3,11,2,12,1,13,0,14,15,16,17)]
    with ThreadPoolExecutor(jobs) as pool:
        for fut in as_completed([pool.submit(one,*a) for a in tasks]):
            t,i,n=fut.result()
            assert i not in table[t]
            table[t][i]=n
            print('ROW',t,i,n,flush=True)
    for t,counts in table.items():
        assert sorted(counts)==list(range(18)) and sum(counts.values())==int(rows[t]['hjb_boxes']) and digest(t+'.net')==rows[t]['sha256']
        print('REPLAY',t,sum(counts.values()),rows[t]['sharp_mm_s'],flush=True)
    print('PLAIN8_PASS',mode,len(verified),sum(sum(c.values()) for c in table.values()),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--level',choices=['ledger','seed','final','all'],default='final')
    a.add_argument('--jobs',type=int,default=1)
    r=a.parse_args();assert 1<=r.jobs<=64
    main(r.level,r.jobs)
