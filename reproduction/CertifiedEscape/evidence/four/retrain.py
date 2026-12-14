"""Reconstruct the archived lineage or rerun one discovery stage on a CUDA device.
For GPU reruns the parent is the archived parent. Output is written only to a new directory.
"""
from pathlib import Path
import os,json,sys,tempfile,shutil,hashlib,subprocess,zipfile,io,argparse
import numpy as np
if not __debug__:raise RuntimeError('Assertions required')
ROOT=Path(__file__).resolve().parent
def sha(data):return hashlib.sha256(data).hexdigest()
def specials():
    tasks=json.loads((ROOT/'improved/jobs.json').read_text())
    extra=json.loads((ROOT/'localized/jobs.json').read_text())
    assert not tasks.keys()&extra.keys()
    return {**tasks,**extra}
def folder_for(tag):
    return ROOT/('localized' if specials()[tag]['slot']=='local' else 'improved')
def special_files(tag):
    job=specials()[tag];src=folder_for(tag)
    out={}
    for name,digest in job['inputs'].items():
        assert Path(name).name==name
        if name=='horizon':data=('%02d\n'%job['h']).encode()
        elif name=='polished.json':
            slot='second' if job['slot']=='local' else job['slot']
            data=(ROOT/'improved'/(slot+'.json')).read_bytes()
        elif name=='lift.py':data=(ROOT/'improved'/name).read_bytes()
        elif name=='accepted.json':data=(src/('accepted%02d.json'%job['h'])).read_bytes()
        elif name.endswith('.net'):data=shipped(name[:-4])
        elif name in ['sections.py','deficit.py']:data=(src/name).read_bytes()
        else:data=(ROOT/name).read_bytes()
        assert sha(data)==digest
        out[name]=data
    return out
def configs():
    pre={'n10b':('s10','220','903','.006','.0015','.0002'),
         'n10c':('n10b','680','927','.004','.0007','.00006'),
         'n10d':('n10c','520','964','.003','.00045','.00003'),
         't11':('t10','600','979','.003','.00045','.00006')}
    out={tag:[10,['-u','learn.py',src,tag,n,seed],e,p,r] for tag,(src,n,seed,e,p,r) in pre.items()}
    out.update(json.loads((ROOT/'runs.json').read_text()))
    for tag,j in specials().items():
        assert tag not in out
        out[tag]=[j[k] for k in ('h','argv','eta','pad','l1')]
    return out
def shipped(tag):
    name=tag+'.net'
    f=ROOT/name
    if f.exists():return f.read_bytes()
    if tag in specials():return (folder_for(tag)/name).read_bytes()
    if tag=='t10':
        return zipfile.ZipFile(ROOT/'origin/t11.zip').read(name)
    return (ROOT/'origin'/name).read_bytes()
def weights(tag):return np.loadtxt(io.BytesIO(shipped(tag)))
def audit():
    with tempfile.TemporaryDirectory() as d:
        subprocess.run([sys.executable,str(ROOT/'seed.py')],check=True,cwd=d)
        assert np.array_equal(np.loadtxt(Path(d)/'s10.net'),weights('s10'))
    for t in ('f050','f080','m00','f120'):
        assert np.array_equal(weights('s10'),weights(t))
    for src,tag,i in [('n10d','t10',6),('t11','m01',9),('m03','f051',2),('m03','f081',5),('m03','f121',7)]:
        w=weights(src);w[56:]*=i*.1
        assert np.array_equal(w,weights(tag)),(tag,i)
    assert (ROOT/'origin/t11.net').read_bytes()==shipped('t11')
    for tag,(h,argv,eta,pad,l1) in configs().items():
        src=argv[2]
        assert argv[0]=='-u' and argv[1] in ('learn.py','correct.py') and argv[3]==tag
        orig=ROOT/'origin'/(tag+'.zip')
        if orig.exists():
            with zipfile.ZipFile(orig) as z:
                assert z.testzip() is None and int(z.read('horizon'))==h
                assert z.read(src+'.net')==shipped(src)
                assert z.read('best.json')==(ROOT/'best.json').read_bytes()
        folder=ROOT/('origin' if orig.exists() else 'results')
        if tag in specials():
            assert special_files(tag)[src+'.net']==shipped(src)
            folder=folder_for(tag)/'results'
        log=(folder/(tag+'.train')).read_text()
        assert 'device Tesla T4' in log and 'seed '+argv[-1]+' initial '+src+' '+sha(shipped(src)) in log
        assert 'EXPORT '+tag+' ' in log
        assert weights(tag).shape==(69,) and all(np.isfinite(weights(tag)))
        print('DISCOVERY_INPUT',tag,src,h,argv[-1],sha(shipped(tag)),flush=True)
    print('LINEAGE_PASS',len(configs()),flush=True)
def gpu(tag,out):
    h,argv,eta,pad,l1=configs()[tag]
    out.mkdir(parents=True,exist_ok=False)
    orig=ROOT/'origin'/(tag+'.zip')
    if tag in specials():
        for name,data in special_files(tag).items():(out/name).write_bytes(data)
    elif orig.exists():
        with zipfile.ZipFile(orig) as z:
            assert all(Path(n).name==n for n in z.namelist())
            z.extractall(out)
    else:
        for name in ('best.json inlet.py history.py past.json radius.py sections.py grid.py replay.py report.py '+argv[1]+' '+argv[2]+'.net').split():
            shutil.copyfile(ROOT/name,out/name)
        (out/'horizon').write_text('%02d\n'%h)
    with open(out/'train.log','w') as f:
        subprocess.run([sys.executable,*argv],cwd=out,env=dict(os.environ,ETA=eta,PAD=pad,L1=l1,OPENBLAS_NUM_THREADS='1'),stdout=f,stderr=subprocess.STDOUT,check=True)
    print('CANDIDATE_ONLY',out/tag,sha((out/(tag+'.net')).read_bytes()),'reference',sha(shipped(tag)))
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--gpu',choices=sorted(configs()))
    a.add_argument('--out',type=Path)
    p=a.parse_args()
    audit()
    if p.gpu:gpu(p.gpu,p.out or Path('new-'+p.gpu))
