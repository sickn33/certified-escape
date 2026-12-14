"""Recompute the complete plateau-preserving certificate from inputs.
The checked numerical upper bounds do not depend on stored tree counts.
"""
import os,sys,hashlib,time,concurrent.futures as cf
from freeze import source
from normalized import normal
from replay import *
from strip import result
import integer_trace,shifted_trace
if not __debug__:raise RuntimeError('Assertions required')
def generate():
    src=source(Path('dual.cpp').read_text())
    for old,new in [
        ('if(mode!=2||zero)abort();st[0].d=1;','if(zero||mode<0||mode>2)abort();if(mode==2)st[0].d=1;'),
        ('ds=I(0);','ds=mode==2?I(0):y.s;'),
        ('ez,es);es=J(0);','ez,es);if(mode==2)es=J(0);'),
        ('if(!ck.verify(i,j,2))bad++;','for(int mode=0;mode<3;mode++)if(!ck.verify(i,j,mode))bad++;')]:
        assert src.count(old)==1,old
        src=src.replace(old,new)
    Path('restricted.cpp').write_text(src)
def compile_all():
    generate()
    for f in ['shape','normalized','restricted','wedge','exit_bound']:
        subprocess.run(['sh','build.sh',f],check=True)
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def fine(tag):
    name=tag+'.net'
    h=digest(name)
    assert Q('.1')<=Q(json.loads(Path('best.json').read_text())['span'])<=Q('.100001')
    assert Path('grid.in').read_text().split()==wire().split()
    assert len(Path(name).read_text().split())==217
    nominal=normal(tag)
    direct=integer_trace.Section(Path('.'),tag)
    shell=direct.enclose(True);phys=direct.enclose(False)
    assert list(nominal[:2])==shell[:2]
    off=result(tag)
    sharp=shifted_trace.Section(Path('.'),tag)
    assert sharp.both(True)[:2]==[off['trace_lo_nm_s'],off['trace_hi_nm_s']]
    assert off['sha256']==h
    return dict(tag=tag,hash=h,strict=list(nominal),strict_at_one=phys,shifted=off,shifted_at_one=sharp.both(False))
def check(tag,workers=1):
    stats=fine(tag);table={}
    seen=set()
    def row(i):
        p=subprocess.run(['./restricted',str(i),str(i+1),tag+'.net','1'],input=wire(),text=True,capture_output=True,env=dict(os.environ,TRACE='1',COUNTCAP='1'))
        t=p.stdout.split()
        assert p.returncode==0 and t[:3]==['TOTAL',str(i),str(i+1)] and len(t)==5 and int(t[3])>0 and t[4]=='0',(p.returncode,t,p.stderr[-500:])
        sub=p.stderr.splitlines()
        assert len(sub)==21 and sub[-1].startswith('DOMINATED ')
        counts=[list(map(int,r.split())) for r in sub[:-1]]
        assert all(len(c)==4 and c[:2]==[i,j] and c[2]>=3 and c[3]==0 for j,c in enumerate(counts))
        assert sum(c[2] for c in counts)==int(t[3])
        return i,[c[2] for c in counts],int(sub[-1].split()[1])
    order=[5,6,8,7,9,10,11,4,12,13,14,15,16,17,0,1,2,3]
    assert sorted(order)==list(range(18)) and 1<=workers<=32
    print('BEGIN',tag,workers,stats['hash'],digest('restricted.cpp'),flush=True)
    with cf.ThreadPoolExecutor(workers) as pool:
        for fut in cf.as_completed([pool.submit(row,i) for i in order]):
            i,counts,dom=fut.result()
            assert i not in table
            table[i]=counts,dom
            print('ROW',i,sum(counts),dom,time.time(),flush=True)
    assert sorted(table)==list(range(18)) and digest(tag+'.net')==stats['hash']
    stats.update(hjb=sum(sum(c) for c,d in table.values()),protected=sum(d for c,d in table.values()),cells=[table[i][0] for i in range(18)])
    stats['total_with_strip']=stats['hjb']+stats['shifted']['strip_boxes']
    print('RESTRICTED_PASS',json.dumps(stats,sort_keys=True),flush=True)
    return stats
if __name__=='__main__':
    compile_all()
    check(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 1)
