"""Alternate arithmetic for the four published final-leg comparisons."""
import csv,math,sys,os,time,subprocess,tempfile,shutil
from fractions import Fraction as Q
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from alternate import compile_cpp,E,HERE,patch,sha
if not __debug__:raise RuntimeError('Assertions required')
def single(h,tag,jobs,smoke):
    # A new Python process imports the correct sections.py for this horizon.
    sys.path.insert(0,str(Path.cwd()))
    import report as p
    if not smoke:import audit4,clear
    assert tag==f'p{h:02d}' and h in (5,8,10,12) and p.target()==h
    rows=list(csv.DictReader((E/'four/results/cases.csv').open()))
    ref,=[t for t in rows if t['case']==tag]
    net=tag+'.net'
    assert sha(net)==ref['sha256']
    const=p.const()
    def run(*cmd,extra=''):
        q=subprocess.run(['./deadline',net,*map(str,cmd)],input=const+extra,
                         text=True,capture_output=True,check=True)
        return q.stdout.split()
    inlet=run('edges',extra=p.edges())
    assert len(inlet)==3 and inlet[0]=='EDGES' and int(inlet[1])>=256 and 0<float(inlet[2])<math.inf
    trace,=p.term(net)
    assert trace[0]==h and trace[1]==int(ref['upper_mm_s'])
    def test(i):
        result=run('hjb',i,i+1)
        assert result[:3]==['HJB4',str(i),str(i+1)] and len(result)==7
        n=int(result[3]);rate,dq,val=map(float,result[4:])
        assert n>0 and n%2==1 and all(map(math.isfinite,(rate,dq,val)))
        assert Q(rate)<Q(-1,1000) and min(dq,val)>0
        return i,n,rate,dq,val
    nroots=1 if smoke else 64
    with ThreadPoolExecutor(jobs) as pool:
        checks=list(pool.map(test,range(nroots)))
    assert [r[0] for r in checks]==list(range(nroots))
    assert sha(net)==ref['sha256']
    if smoke:
        print('CLOCK_SAMPLE_ONLY',tag,checks[0][1],flush=True)
        return
    data=dict(hjb_boxes=sum(r[1] for r in checks),rate_hi=max(r[2] for r in checks),
              dq_lo=min(r[3] for r in checks),B_lo=min(r[4] for r in checks),trace=[trace])
    audit4.configure(tag)
    audit4.terminal(tag,trace[1])
    shifted=clear.prove(tag,data)
    mm=shifted['shifted_mm_s']
    assert mm==int(ref['shifted_mm_s'])
    assert mm*1000-int(ref['witness_um_s'])==int(ref['shifted_gap_um_s'])
    print('ALTERNATE_CLOCK',tag,nroots,data['hjb_boxes'],data['rate_hi'],inlet[1],trace[2],
          trace[1],mm,ref['sha256'],flush=True)
def run(jobs,smoke):
    sys.path.insert(0,str(E/'four'))
    import cases,anchors,test
    assert 1<=jobs<=32
    for f in ('test.cpp','outward.h'):
        shutil.copyfile(HERE/f,f)
    anchors.build()
    compile_cpp('test')
    test.verify()
    shutil.copyfile(E/'four/deadline.cpp','deadline.cpp')
    print('CLOCK_SOURCES',sha('deadline.cpp'),sha('outward.h'),sha('anchors.h'),flush=True)
    patch('deadline.cpp','#include "mp.h"','#include "outward.h"')
    patch('deadline.cpp','int main(int argc,char**argv){','int main(int argc,char**argv){if(!environment_ok())return 2;')
    compile_cpp('deadline')
    print('CLOCK_BUILD',subprocess.check_output(['c++','--version'],text=True).splitlines()[0],flush=True)
    start=time.monotonic()
    for h in (5,8,10,12):
        tag=f'p{h:02d}'
        d=Path.cwd()/tag
        d.mkdir()
        cases.setup(d,h)
        cases.prepare_refined(d,h,tag,'local')
        shutil.copy2('deadline',d/'deadline')
        env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1')
        env.pop('NODE_CAP',None)
        subprocess.run([sys.executable,'-u',str(HERE/'clocks.py'),'--case',str(h),tag,
                        str(jobs),str(int(smoke))],cwd=d,env=env,check=True)
    if smoke:print('CLOCK_SMOKE_ONLY',4,flush=True)
    else:print('ALTERNATE_CLOCK_PASS',4,256,round(time.monotonic()-start,3),flush=True)
if __name__=='__main__':
    if len(sys.argv)==6 and sys.argv[1]=='--case':
        single(int(sys.argv[2]),sys.argv[3],int(sys.argv[4]),bool(int(sys.argv[5])))
    else:
        import argparse
        parser=argparse.ArgumentParser(description=__doc__)
        parser.add_argument('--jobs',type=int,default=1)
        parser.add_argument('--smoke',action='store_true')
        r=parser.parse_args()
        base=Path.cwd()
        with tempfile.TemporaryDirectory(prefix='alt-clocks-') as name:
            try:
                os.chdir(name)
                run(r.jobs,r.smoke)
            finally:os.chdir(base)
