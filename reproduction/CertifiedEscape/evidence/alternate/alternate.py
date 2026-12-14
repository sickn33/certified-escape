"""Optional independent arithmetic check for the C22 differential and terminal tests.
The original HJB reductions and the MPFR proof are still in the trust base.
"""
from pathlib import Path
import tempfile,sys,os,json,shutil,hashlib,subprocess,argparse,time
if not __debug__:raise RuntimeError('Assertions required')
HERE=Path(__file__).resolve().parent
E=HERE.parent
sys.dont_write_bytecode=True
def sha(f):
    return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def compile_cpp(name):
    subprocess.run(['c++','-std=c++17','-pthread','-O3','-fno-fast-math',
                    '-ffp-contract=off','-frounding-math',name+'.cpp','-o',name],check=True)
def patch(file,a,b,required=True):
    p=Path(file);s=p.read_text()
    if not required and a not in s:return
    assert s.count(a)==1,(file,a,s.count(a))
    p.write_text(s.replace(a,b))
def prepare():
    capture=json.loads((E/'strict/results/capture-c22.json').read_text())
    reference=json.loads((E/'masslift/results/c22.json').read_text())
    assert capture['tag']==reference['tag']=='c22'
    assert capture['inputs']['c22.net']==reference['sha256']=='51614f9c1e88382847a96b9129b906b546add67c3a2e3ca5ec80509caef00c89'
    for f,expected in capture['inputs'].items():
        assert Path(f).name==f
        src=E/'masslift'/('dual-c22.cpp' if f=='dual.cpp' else f)
        assert sha(src)==expected
        shutil.copyfile(src,f)
    for f in ('check.cpp','tent.cpp','gain.h','derive.py','section.cpp','integer_tent.py','best.json','proof.py'):
        shutil.copyfile(E/'masslift'/f,f)
    for f in ('test.cpp','outward.h'):
        shutil.copyfile(HERE/f,f)
    import anchors,test
    anchors.build()
    compile_cpp('test')
    test.verify()
    sys.path[:0]=[str(E/'replay'),str(Path.cwd())]
    import parallel_trees as q
    assert sha(q.__file__)==capture['driver']
    q.generate()
    assert sha('waves.cpp')==capture['compiled_source']
    subprocess.run([sys.executable,'derive.py'],check=True)
    for f in ('waves.cpp','lift.cpp','check.cpp'):
        patch(f,'#include "mp.h"','#include "outward.h"')
        patch(f,"-HI('/',1,1000)",'-above(1./1000.)',f!='lift.cpp')
    patch('waves.cpp','!mpfr_buildopt_tls_p()','!environment_ok()')
    patch('waves.cpp','auto worker=[&](){','auto worker=[&](){require(environment_ok());')
    for f in ('lift.cpp','shift_tent.cpp','section.cpp'):
        patch(f,'int main(int argc,char**argv){','int main(int argc,char**argv){if(!environment_ok())return 2;')
    # The first full run closed every main tree. The one-ulp padding
    # then overestimated the *input* 1/80. Compare the exact dyadics here.
    from fractions import Fraction as Q
    span=float.fromhex('0x1.999999999999ap-4')
    eighth=float.fromhex('0x1.999999999999ap-7')
    assert Q(span)>Q(1,10) and Q(eighth)==Q(span)/8 and Q(eighth)>Q(1,80)
    assert float(Path('grid.in').read_text().split()[2])==span
    patch('shift_tent.cpp','I(h).l>(I(1)/10).l&&h*.125>=(I(1)/80).h',
          'h==0x1.999999999999ap-4 && h*.125==0x1.999999999999ap-7')
    print('SPAN_EXACT',*span.as_integer_ratio(),*eighth.as_integer_ratio(),flush=True)
    for name in ('waves','lift','shift_tent','section'):compile_cpp(name)
    print('ALTERNATE_INPUTS',sha('dual.cpp'),sha('c22.net'),sha('outward.h'),sha('anchors.h'),flush=True)
    print('ALTERNATE_BUILD',subprocess.check_output(['c++','--version'],text=True).splitlines()[0],flush=True)
    return q,reference,capture
def extra(ref):
    import proof as p
    k=ref['offset_ppm']
    assert k==249 and ref['excess_ppm']==86
    p.identities(k)
    with open('grid.in') as stream:
        r=subprocess.run(['./lift','0','18','c22.net',str(k)],stdin=stream,env={**os.environ,'TRACE':'1','COUNTCAP':'1'},
                         capture_output=True,text=True,check=True)
    trans=p.tally(r.stdout.split(),r.stderr.split('DOMINATED')[0].splitlines(),k)
    tent=p.contact('c22',k)
    assert trans['roots']==720 and tent['roots']==360
    for name,excess in [('exit',0),('wet',86)]:
        lo,hi=p.fixed('c22',k+excess)
        known=ref[name]['nm_s']
        assert 0<lo<hi and max(lo,known[0])<=min(hi,known[1])
        assert (hi+999999)//1000000==ref[name]['mm_s']
        if name=='wet':assert hi<ref['target_nm_s']
        print('ALTERNATE_TRACE',name,lo,hi,(hi+999999)//1000000,flush=True)
    print('ALTERNATE_SHIFT',k,trans['nodes'],tent['nodes'],tent['rate_max'],flush=True)
    return trans['nodes']+tent['nodes']
def run(jobs,smoke):
    q,ref,original=prepare()
    assert 1<=jobs<=32
    # No original count enters the enclosure or split decision.
    stop=1 if smoke else 18
    start=time.monotonic()
    trees=q.traverse('c22',jobs,0,stop,quota=1536)
    assert sorted(trees)==[(i,j) for i in range(20*stop) for j in range(4)]
    nodes=sum(a for a,b in trees.values())
    implied=sum(b for a,b in trees.values())
    comp={(i,m):(n,b) for i,m,n,b in original['trees']}
    assert len(comp)==1440
    changed=sum(x!=comp[key] for key,x in trees.items())
    print('ALTERNATE_DIFFERENTIAL',len(trees),nodes,implied,changed,flush=True)
    print('ALTERNATE_SECONDS',round(time.monotonic()-start,3),flush=True)
    if smoke:
        print('SMOKE_ONLY',len(trees),nodes,flush=True)
        return
    assert sha('c22.net')==ref['sha256']
    added=extra(ref)
    print('ALTERNATE_PASS c22',len(trees),nodes,added,nodes+added,ref['exit']['mm_s'],flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--jobs',type=int,default=1)
    a.add_argument('--smoke',action='store_true')
    r=a.parse_args()
    base=Path.cwd()
    with tempfile.TemporaryDirectory(prefix='outward-c22-') as name:
        try:
            os.chdir(name)
            run(r.jobs,r.smoke)
        finally:os.chdir(base)
