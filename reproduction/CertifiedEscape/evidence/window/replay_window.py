"""Replay the clock continuum. The full command also uses the three base clock proofs."""
from pathlib import Path
import math,sys,subprocess,csv,hashlib,json,io
import concurrent.futures as cf
from choose import test,label
from lower import F,speed
import link
if not __debug__:raise RuntimeError('Assertions required')
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def decode(lines,j):
    assert len(lines)==3
    a=[]
    for head,line in zip(['ENTRANCE','EXIT','EXTEND'],lines):
        parts=line.split()
        assert parts[:2]==[head,str(j)] and len(parts)==(6 if head=='EXTEND' else 4)
        if head=='EXTEND':assert parts[2:4]==['0',str(j+1)]
        assert int(parts[-2])>0 and math.isfinite(float(parts[-1])) and float(parts[-1])<0
        a.append(int(parts[-2]))
    return a
def arb_counts(text):
    sel={}
    for line in text.splitlines():
        if line.startswith('SQUARE '):
            k,a,b,c=map(int,line.split()[1:])
            assert 20<=k<48 and k not in sel and min(a,b,c)>0
            sel[k]=[a,b,c]
    assert set(sel)==set(range(20,48))
    return sel
def summary():
    logs=[json.loads(i) for i in Path('select.log').read_text().splitlines()]
    assert sorted(x['j'] for x in logs)==list(range(20,48))
    arb=arb_counts(Path('results/square.log').read_text())
    out=io.StringIO()
    w=csv.writer(out,lineterminator='\n')
    w.writerow('first_1_400 last_1_400 base_graph order cap_mm_s entry_mpfr exit_mpfr flow_mpfr entry_arb exit_arb flow_arb graph_sha256 base_sha256'.split())
    total=[0]*6
    for v in sorted(logs,key=lambda t:t['j']):
        j=v['j'];base=label(j);coef=Path('chosen')/(str(j)+'.coef')
        degree=int(coef.read_text().split()[0])
        assert v['degree']==degree and 1<=degree<=3 and not v['tries']
        numbers=decode(v['proof'],j)+arb[j]
        total=[a+b for a,b in zip(total,numbers)]
        w.writerow([j,j+1,base,degree,410,*numbers,digest(coef),digest(base+'.net')])
    assert total==[33314,892,136372,48936,1258,521220]
    return out.getvalue()
def main(level,jobs,folder):
    assert level in ('ledger','final','all') and 1<=jobs<=32
    link.compare(folder)
    assert summary()==Path('results/continuum.csv').read_text()
    assert speed(F(1,20))+F('.410')>F('817.000')
    # The point T=.05 itself has a certified sign ceiling of 817.000 m/s.
    subprocess.run(['sh','build.sh','transport'],check=True)
    records={r['j']:r for r in map(json.loads,Path('select.log').read_text().splitlines())}
    def one(j):
        data,err=test(j,'chosen/%d.coef'%j,410)
        assert err is None,(j,err)
        assert decode(data,j)==decode(records[j]['proof'],j)
        return j
    with cf.ThreadPoolExecutor(jobs) as pool:
        assert set(pool.map(one,range(20,48)))==set(range(20,48))
    for script in ('lower','alternate','negative'):
        text=subprocess.check_output([sys.executable,script+'.py'],text=True)
        assert text==Path('results',script+'.txt').read_text()
        print(text.splitlines()[-1],flush=True)
        if script=='negative':assert text.count('REJECT ')==29
    if level!='ledger':
        text=subprocess.check_output([sys.executable,'square.py',str(jobs)],text=True)
        fresh=arb_counts(text)
        assert set(fresh)==set(arb_counts(Path('results/square.log').read_text()))
        print('ARB_RECOMPUTED',sum(x[2] for x in fresh.values()),flush=True)
    print('CONTINUUM_PASS',level,28,410,136372,33314,892,flush=True)
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2]),Path(sys.argv[3]))
