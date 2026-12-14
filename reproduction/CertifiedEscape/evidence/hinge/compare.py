"""Check the plan and match each cloud record to the independent ex-post replay."""
from check_all import *
import csv
if not __debug__:raise RuntimeError('Assertions required')
def table(p):
    rows={}
    lines=Path(p).read_text().splitlines()
    plan=[tuple(map(int,row.split(','))) for row in Path('plan.csv').read_text().splitlines()]
    validate(plan)
    assert lines[0].split()==['START',str(len(plan)),digest('plan.csv'),digest('improved.json')]
    assert not any(line.startswith('FAILED') for line in lines)
    for line in lines:
        if not line.startswith('PASS '):continue
        row=line.split();assert len(row)==8
        _,i,x,y,floor,launch,sweep,h=row
        i,x,y,floor,launch,sweep=map(int,[i,x,y,floor,launch,sweep])
        assert i not in rows and plan[i]==(x,y)
        assert launch>0 and sweep==1254 and floor>1731*10**9
        assert h==digest('segments/part%03d.json.gz'%i)
        rows[i]=[i,x,y,floor,launch,sweep,h]
    assert sorted(rows)==list(range(len(plan)))
    data=[rows[i] for i in sorted(rows)]
    end=[len(plan),min(r[3] for r in data),sum(r[4] for r in data),sum(r[5] for r in data)]
    assert lines[-1].split()==['UNIFORM_FLOOR',*map(str,end)]
    return data,end
def compare(c1,c2,path):
    a,e=table(c1)
    assert (a,e)==table(c2)
    assert e==[83,1731007322785,1031936,104082]
    with open(path,'w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow('index h_lo_ppm h_hi_ppm floor_nm_s launch_pieces outgoing_pieces sha256'.split())
        out.writerows(a)
    print('MATCHED',*e,flush=True)
if __name__=='__main__':
    args=sys.argv[1:] or ['results/generation.log','results/recheck.log','results/hinges.csv']
    compare(*args)
