"""Optional T4 discovery replay. Work on private copies. Never overwrite proof inputs."""
import os,sys,subprocess,tempfile,shutil,hashlib
from pathlib import Path
src=Path(__file__).resolve().parent
dst=Path(tempfile.mkdtemp(prefix='training-',dir=src))
print('New directory',dst,flush=True)
for f in ['check.cpp','trace.cpp','jet.cpp','curvature.h','build.sh','mp.h','neural.h','cert.py','replay.py','grid.py','model.py','train.py','dense.py','descent1.py','descent3.py','descent4.py','descent6.py','descent7.py','descent10.py','descent12.py','descent14.py','descent16.py','descent17.py','descent18.py','descent20.py','descent22.py','descent25.py','descent27.py','descent28.py','descent29.py','descent30.py','descent31.py','descent32.py','dense_probe.py','a16.local','a16.seed','local_refine.py','best.json']:
    shutil.copy(src/f,dst/f)
os.chdir(dst)
def cmd(*args):subprocess.run(args,check=True)
def py(*args):cmd(sys.executable,*args)
for target in ['check','trace','jet']:cmd('sh','build.sh',target)
py('model.py')
py('train.py')
def match(s):
    if (src/(s+'.net')).read_bytes()!=Path(s+'.net').read_bytes():
        raise RuntimeError('GPU path diverged at '+s+'. Verify the changed parameters separately.')
for s in ('r0','r1','r2','r3','r4'):match(s)
py('cert.py','r0','r1')
py('dense.py','r1')
def step(version,parent,child,goal,accepted=True):
    py('descent'+version+'.py',parent,child,str(goal))
    py('dense.py',child);match(child)
    if int(child[1:])>=15:
        py('dense_probe.py',child)
        with open(child+'.pts','ab') as f:f.write(Path(child+'.probe').read_bytes())
    if child=='a16':
        a=Path('a16.local').read_text().splitlines()[0].split()
        with open('a16.pts','a') as f:print(17,4,1,*a[2:5],file=f)
    if accepted:py('cert.py',child)
    else:
        sys.path.insert(0,str(dst))
        from replay import wire
        r=subprocess.run(['./check','0','18',child+'.net','1',child+'.pts'],input=wire(),text=True,capture_output=True)
        assert r.returncode==3 and 'WITNESS ' in r.stdout
step('1','r1','a1',0.004)
step('1','a1','a2',0.006)
step('3','a1','a3',0.005,False)
step('4','a1','a4',0.005)
step('4','a4','a5',0.003,False)
step('6','a4','a6',0.003)
step('7','a6','a7',0.003)
step('7','a7','a8',0.003,True)
step('7','a8','a9',0.003,False)
step('10','a8','a10',0.0015,True)
step('10','a10','a11',0.003,True)
step('12','a11','a12',0.0025,True)
step('12','a12','a13',0.003,False)
step('14','a12','a14',0.0015,True)
step('14','a14','a15',0.0025,False)
step('16','a14','a16',0.0015,False)
step('17','a14','a17',0.0025,False)
step('18','a14','a18',0.0015,True)
step('18','a18','a19',0.0025,True)
step('20','a19','a20',0.0025,True)
step('20','a20','a21',0.0025,True)
step('22','a21','a22',0.0025,True)
step('22','a22','a23',0.003,True)
step('22','a23','a24',0.0015,True)
step('25','a24','a25',0.003,True)
step('25','a25','a26',0.0015,True)
step('27','a25','a27',0.0025,False)
step('28','a25','a28',0.0025,True)
step('29','a28','a29',0.0025,True)
step('30','a29','a30',0.0025,True)
step('31','a30','a31',0.0025,False)
step('32','a30','a32',0.0025,True)
