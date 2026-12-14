"""Run from the package directory. The CSV is output, never a proof input."""
from replay import *
import csv
def invoke(cmd,rc=0):
    p=subprocess.run(cmd,input=wire(),text=True,capture_output=True)
    if p.returncode!=rc:raise RuntimeError((cmd,p.returncode,p.stdout[-300:]))
    return p.stdout.strip()
def run(tag):
    name=tag+'.net'
    h=hashlib.sha256(Path(name).read_bytes()).hexdigest()
    baseline=tag=='r0'
    if baseline:
        assert len(Path(name).read_text().split())==113 and not any(map(float,Path(name).read_text().split()[104:]))
        assert invoke(['./check','0','18',name,'1','r0.pts'],3).startswith('WITNESS ')
    engine='./jet' if tag.startswith('a') and int(tag[1:])>=7 else './check'
    out=invoke([engine,'0','18',name,str(int(not baseline))]).split()
    assert out[:3]==['TOTAL','0','18'] and out[4:]==['0'] and int(out[3])>0
    m,b,e=invoke(['./trace',name]).split()
    assert float(m)>0
    upper=Q(float(e))
    d=json.loads(Path('best.json').read_text())
    x,z=[list(map(Q,d[k])) for k in ('x','z')]
    assert 0<x[0]<Q('6378.137')/RSOI<R0/RSOI<1<x[-1] and z[0]==-1 and z[-1]==1 and z[10]==0
    assert all(a<b for row in [x,z] for a,b in zip(row,row[1:]))
    n=Q(3228,2028)
    assert n>1+Q(d['span']) and (n-1)/(n-1+Q(1,20))>Q(float(.85))
    if baseline:
        upper=min(upper,max(terminal_upper([list(map(Q,r)) for r in d[k]],x,z) for k in ['U','H']))
    mm=math.isqrt(int(upper*MU/RSOI*10**12))+1
    if baseline:assert mm==1735461
    assert h==hashlib.sha256(Path(name).read_bytes()).hexdigest()
    return [tag,h,mm,out[3],b,144,'0' if baseline else '0.001']
if __name__=='__main__':
    with open('replay.csv','w') as f:
        c=csv.writer(f)
        c.writerow('id sha256 upper_mm_s hjb_boxes terminal_boxes initial_boxes strict_margin'.split())
        for tag in sys.argv[1:]:
            row=run(tag);print(*row,flush=True);c.writerow(row);f.flush()
