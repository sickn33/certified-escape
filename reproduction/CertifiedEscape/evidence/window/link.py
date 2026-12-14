"""Recreate the three base clock domains and tie them to the audited proof code."""
import os,sys,hashlib,subprocess,tempfile,shutil,json
from pathlib import Path
assert __debug__
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def compare(folder):
    folder=Path(folder).resolve()
    sys.path.insert(0,str(folder))
    import cases
    assert Path('net.hpp').read_bytes()==(folder/'deadline.cpp').read_bytes().split(b'struct Rate')[0]
    for f in ('mp.h','build.sh'):assert sha(f)==sha(folder/f)
    for t in (8,10,12):
        with tempfile.TemporaryDirectory() as ss:
            d=Path(ss)
            tag='p%02d'%t
            cases.setup(d,t);cases.prepare_refined(d,t,tag,'local')
            calc=subprocess.check_output([sys.executable,'-c',"from report import const,edges;print(const()+edges(),end='')"],cwd=ss)
            assert Path(tag+'.in').read_bytes()==calc
            assert sha(d/(tag+'.net'))==sha(tag+'.net')
            print('BASE_CLOCK',t,sha(tag+'.in'),sha(tag+'.net'),flush=True)
    rows=[json.loads(i) for i in (folder/'path/results/trials.jsonl').read_text().splitlines()]
    x={str(t):max([r for r in rows if r['target']==t and r['success']],key=lambda v:v['speed'])['params'] for t in (5,8,10,12)}
    assert json.loads(Path('anchors.json').read_text())==x
if __name__=='__main__':compare(sys.argv[1])
