"""Run a second tree traversal from coefficients alone, then compare it with a completed archive.

The first command never reads a reference count. The second runs the remaining
checks, including point, boundary, trace and mutation tests, with the original inputs.
The standard parallel_trees.py command also repeats the expensive traversal.
"""
import contextlib,hashlib,io,json,os,subprocess,sys,tempfile,time
from pathlib import Path
import parallel_trees as trees
if not __debug__:raise RuntimeError('Assertions required')
def keys(tag):
    return [tag+'.net','dual.cpp','mp.h','curvature.h','neural.h','build.sh','grid.in']
def hashes(tag):
    return {f:trees.sha(f) for f in keys(tag)}
def produce(tag,jobs,target):
    assert len(tag)==3 and tag[0]=='c' and tag[1:].isdigit()
    assert 1<=jobs<=32 and not target.exists()
    src=hashes(tag)
    start=time.time()
    print('COEFFICIENTS_ONLY',tag,jobs,src[tag+'.net'],flush=True)
    trees.compile_here()
    class Copy(io.StringIO):
        def write(self,s):
            sys.__stdout__.write(s)
            sys.__stdout__.flush()
            return super().write(s)
    with contextlib.redirect_stdout(Copy()) as buf:
        rec=trees.traverse(tag,jobs)
    waves=buf.getvalue().splitlines()
    assert src==hashes(tag)
    t=[[k,m,*rec[k,m]] for k,m in sorted(rec)]
    data=dict(tag=tag,workers=jobs,started=start,finished=time.time(),inputs=src,
        capture=trees.sha(__file__),driver=trees.sha(trees.__file__),compiled_source=trees.sha('waves.cpp'),
        compiler=subprocess.check_output(['c++','--version'],text=True).splitlines()[0],
        trees=t,waves=waves)
    target.write_text(json.dumps(data,sort_keys=True,indent=1)+'\n')
    print('TRAVERSAL_COMPLETE',tag,len(t),sum(n for _,_,n,_ in t),trees.sha(target),flush=True)
def verify_capture(file,tag,workers):
    raw=json.loads(file.read_text())
    assert raw['tag']==tag and raw['workers']==workers and 1<=workers<=32
    assert raw['inputs']==hashes(tag) and raw['driver']==trees.sha(trees.__file__)
    assert raw['capture']==trees.sha(__file__) and 0<raw['started']<raw['finished']
    trees.generate()
    assert raw['compiled_source']==trees.sha('waves.cpp')
    print('CHECK_STORED_TRAVERSAL',tag,trees.sha(file),flush=True)
    print('SHARED_DRIVER',raw['driver'],raw['compiled_source'],flush=True)
    rec={}
    for k,m,count,excluded in raw['trees']:
        assert all(type(v)==int for v in (k,m,count,excluded))
        assert (k,m) not in rec and count>0 and count%2==1 and 0<=2*excluded<=count+1
        rec[k,m]=(count,excluded)
    assert sorted(rec)==[(k,m) for k in range(360) for m in range(4)]
    prev=0
    for i,line in enumerate(raw['waves']):
        name,a,b,c=line.split()
        a,b,c=map(int,(a,b,c))
        assert name=='WAVE' and b>prev and (b+c)%2==0 and b+c>=1440
        if i<len(raw['waves'])-1:assert a==1+i*5 and c>0
        else:assert c==0 and (a==1 or 1+(i-1)*5<a<=1+i*5)
        print(line,flush=True)
        prev=b
    assert prev==sum(n for n,d in rec.values())
    trees.compare(rec,tag)
    return [[i,j,sum(rec[20*i+j,m][0] for m in range(4)),0] for i in range(18) for j in range(20)]
def main():
    if len(sys.argv)==5 and sys.argv[1]=='produce':
        produce(sys.argv[2],int(sys.argv[3]),Path(sys.argv[4]))
        return
    assert len(sys.argv)==4 and sys.argv[1]=='compare'
    import strict
    p=Path(sys.argv[2]).resolve()
    f=Path(sys.argv[3]).resolve()
    workers=json.loads(f.read_text())['workers']
    h=trees.sha(p)
    assert Path(str(p)+'.sha256').read_text().split()==[h,p.name]
    with tempfile.TemporaryDirectory(prefix='tree-pass-') as name:
        os.chdir(name)
        strict.go(p,h,workers,True,shared=lambda t,w:verify_capture(f,t,w))
if __name__=='__main__':main()
