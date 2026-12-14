"""Small work-sharing regression and rejection tests with a clean copy of C21."""
from pathlib import Path
import tempfile,io,zipfile,os,subprocess
import parallel_trees as q
if not __debug__:raise RuntimeError('Assertions required')
HERE=Path(__file__).resolve().parent
def reject(f,*args):
    try:f(*args)
    except AssertionError:return
    raise AssertionError('The corrupted coverage record was accepted')
def run():
    path=HERE.parent/'strict/clearance-c21.zip'
    assert Path(str(path)+'.sha256').read_text().split()==[q.sha(path),path.name]
    with zipfile.ZipFile(path) as z:
        inner=z.read('clearance-c21/premise.zip')
    with tempfile.TemporaryDirectory(prefix='tree-smoke-') as name:
        d=Path(name)
        with zipfile.ZipFile(io.BytesIO(inner)) as z:
            assert z.testzip() is None
            for key in ('mp.h','grid.in','neural.h','curvature.h','build.sh','dual.cpp','c21.net','zero.net','results/c21.roots'):
                (d/key).parent.mkdir(exist_ok=True,parents=True)
                (d/key).write_bytes(z.read('case319-c21/'+key))
        old=Path.cwd()
        try:
            os.chdir(d)
            q.compile_here()
            subprocess.run(['sh','build.sh','dual'],check=True)
            data=(d/'grid.in').read_text()
            ref=subprocess.run(['./dual','0','1','c21.net','1'],text=True,input=data,
                capture_output=True,check=True,env=dict(os.environ,TRACE='1',COUNTCAP='1'))
            assert ref.stdout.strip()=='TOTAL 0 1 1604 0'
            truth=None
            for jobs,quota in ((1,3),(2,67),(2,2048)):
                got=q.traverse('c21',jobs,0,1,quota)
                q.compare(got,'c21',0,1)
                if truth is None:truth=got
                assert truth==got
                assert ref.stderr.splitlines()[:-1]==['0 %d %d 0'%(j,sum(got[j,k][0] for k in range(4))) for j in range(20)]
            a=dict(truth);del a[0,1];reject(q.compare,a,'c21',0,1)
            a=dict(truth);a[1,2]=(a[1,2][0]+2,a[1,2][1]);reject(q.compare,a,'c21',0,1)
            a=dict(truth);a[3,0]=(a[3,0][0],a[3,0][1]+1);reject(q.compare,a,'c21',0,1)
            for net,workers,quota in (('zero.net',1,3),('c21.net',0,3),('c21.net',1,0)):
                bad=subprocess.run(['./waves','0','1',net,str(workers),str(quota)],input=data,text=True,capture_output=True)
                assert bad.returncode==2 and 'CLOSED_TREES' not in bad.stdout
            print('SCHEDULER_PASS 80 1604 6')
        finally:os.chdir(old)
if __name__=='__main__':run()
