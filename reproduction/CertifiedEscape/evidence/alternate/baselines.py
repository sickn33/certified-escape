"""Recheck the three unrestricted-contact comparators using the second arithmetic."""
from pathlib import Path
from fractions import Fraction as Q
import hashlib,sys,subprocess,os,csv,io,zipfile,tempfile,shutil,time,math,argparse
from concurrent.futures import ThreadPoolExecutor
from alternate import compile_cpp,E,HERE,patch,sha
import anchors,test
if not __debug__:raise RuntimeError('Assertions required')
U=Q('398600.44')/(Q('6578.137')*Q('140.56362666731277'))
def terminal(net,data):
    r=subprocess.run(['./sharp',net],input=data,capture_output=True,check=True)
    margin,n,high,low=r.stdout.split()
    assert int(n)==16640 and float(margin)>0
    lo,hi=Q(float(low)),Q(float(high))
    assert 0<lo<=hi
    def floor(v):return math.isqrt(int(v*U*10**24))
    pair=(floor(lo),floor(hi)+1)
    assert 0<pair[1]-pair[0]<=8
    return pair
def check(tag,net,data,ref,executable,jobs,smoke):
    h=sha(net)
    assert h==ref[0]
    w=[float(v) for v in Path(net).read_text().split()]
    assert len(w)==(217 if tag=='b08' else 113)
    assert all(math.isfinite(v) and abs(v)<=100 for v in w)
    assert (not any(w[204 if tag=='b08' else 104:]))==(tag=='r0')
    lo,hi=terminal(net,data)
    assert max(lo,ref[1])<=min(hi,ref[2]) and (hi+999999)//1000000==ref[3]
    modes=3 if tag=='r0' else 4
    def unit(cell):
        i,j=divmod(cell,20)
        env=dict(os.environ,TRACE='1',ONE_CELL=str(cell))
        p=subprocess.run(['./'+executable,str(i),str(i+1),net,str(int(tag!='r0'))],
                         input=data,env=env,capture_output=True,check=True)
        a,b,count,fail=map(int,p.stderr.split())
        assert (a,b,fail)==(i,j,0) and count>=modes and (count-modes)%2==0
        assert p.stdout.decode().split()==['TOTAL',str(i),str(i+1),str(count),'0']
        return 20*a+b,count
    keys=list(range(1 if smoke else 360))
    start=time.monotonic()
    with ThreadPoolExecutor(jobs) as pool:
        results=list(pool.map(unit,keys))
    assert [i for i,n in results]==keys and sha(net)==h
    label='RAW_SAMPLE' if smoke else 'ALTERNATE_RAW'
    print(label,tag,len(keys),len(keys)*modes,sum(n for i,n in results),lo,hi,ref[3],h,
          round(time.monotonic()-start,3),flush=True)
def main(jobs,smoke):
    assert 1<=jobs<=32
    for f in ('test.cpp','outward.h'):
        shutil.copyfile(HERE/f,f)
    anchors.build()
    compile_cpp('test')
    test.verify()
    archive=E/'plain12/width12.zip'
    assert archive.with_suffix('.zip.sha256').read_text().split()==[sha(archive),archive.name]
    src=E/'plain8'
    with zipfile.ZipFile(archive) as z:
        def pull(key):return z.read('width12/'+key)
        assert not z.testzip() and pull('best.json')==(src/'best.json').read_bytes()
        data=pull('grid.in')
        assert data==(E/'masslift/grid.in').read_bytes()
        fields=data.split()
        assert len(fields)==7+19+21+2*37*41
        assert fields[:2]==[b'18',b'20']
        assert all(math.isfinite(float(x)) for x in fields)
        print('RAW_INPUTS',sha(src/'best.json'),sha(E/'masslift/grid.in'),sha('outward.h'),sha('anchors.h'),flush=True)
        print('RAW_BUILD',subprocess.check_output(['c++','--version'],text=True).splitlines()[0],flush=True)
        for width,tags in ((8,['r0','a30']),(12,['b08'])):
            for name in ('check.cpp','jet.cpp','sharp.cpp','curvature.h','neural.h'):
                if width==8:shutil.copyfile(src/name,name)
                else:Path(name).write_bytes(pull(name))
            patch('check.cpp','#include "mp.h"','#include "outward.h"')
            patch('check.cpp',"-HI('/',1,1000)",'-above(1./1000.)')
            for f in ('check.cpp','sharp.cpp'):
                patch(f,'int main(int argc,char**argv){','int main(int argc,char**argv){if(!environment_ok())return 2;')
            marker='for(int i=i0;i<i1;i++)for(int j=0;j<m;j++){'
            patch('check.cpp',marker,marker+'\n   if(!getenv("ONE_CELL"))return 2;\n   if(i*m+j!=atoi(getenv("ONE_CELL")))continue;')
            compile_cpp('sharp')
            compile_cpp('jet')
            if width==8:compile_cpp('check')
            for tag in tags:
                net=tag+'.net'
                if width==8:
                    shutil.copyfile(src/net,net)
                    row,=[r for r in csv.DictReader((src/'curve.csv').read_text().splitlines()) if r['checkpoint']==tag]
                    ref=(row['sha256'],int(row['trace_lower_nm_s']),int(row['trace_upper_nm_s']),int(row['sharp_mm_s']))
                else:
                    Path(net).write_bytes(pull(net))
                    row,=[r for r in csv.DictReader(io.StringIO(pull('certified.csv').decode())) if r['id']==tag]
                    ref=(row['sha256'],int(row['trace_lo_nm_s']),int(row['trace_hi_nm_s']),int(row['ceiling_mm_s']))
                assert ref[3]=={'r0':1735461,'a30':1733826,'b08':1733796}[tag]
                check(tag,net,data,ref,'check' if tag=='r0' else 'jet',jobs,smoke)
    if smoke:print('RAW_SMOKE_ONLY',3,flush=True)
    else:print('ALTERNATE_RAW_PASS',3,1080,3960,flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',type=int,default=1)
    parser.add_argument('--smoke',action='store_true')
    r=parser.parse_args()
    base=Path.cwd()
    with tempfile.TemporaryDirectory(prefix='alt-raw-') as name:
        try:
            os.chdir(name)
            main(r.jobs,r.smoke)
        finally:os.chdir(base)
