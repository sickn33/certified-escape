"""Implication of the previously certified residual margin. Does not verify its premise."""
from replay import *
from cert import invoke
def result(tag):
    name=tag+'.net'
    h=hashlib.sha256(Path(name).read_bytes()).hexdigest()
    d=json.loads(Path('best.json').read_text())
    X,Z=[list(map(Q,d[k])) for k in ('x','z')]
    assert 0<X[0]<Q('6378.137')/RSOI<R0/RSOI<X[1]<1<X[-1]
    assert Z[0]==-1 and Z[10]==0 and Z[-1]==1 and Q(d['span'])>0
    assert all(a<b for row in [X,Z] for a,b in zip(row,row[1:]))
    assert Path('grid.in').read_text().split()==wire().split()
    mode,count,v,a,b,r,m=invoke(['./wedge',name]).split()
    assert mode=='STRIP' and int(count)>=180
    assert all(float(k)>0 for k in [v,a,b,r,m]) and Q(float(m))<Q(1,1000)
    queue=[]
    for mode in ['0','1']:
        margin,boxes,hi,lo=invoke(['./exit_bound',name,mode]).split()
        assert float(margin)>0 and int(boxes)==960 and 0<float(lo)<=float(hi)
        queue.append((float(lo),float(hi)))
    lo=max(x for x,y in queue);hi=max(y for x,y in queue)
    def rate(e,u):
        return math.isqrt(int(Q(float(e))*MU/RSOI*u*u*10**6))
    lower=rate(lo,10**9);upper=rate(hi,10**9)+1
    assert upper-lower in (1,2)
    mm=rate(hi,1000)+1
    assert h==hashlib.sha256(Path(name).read_bytes()).hexdigest()
    return dict(id=tag,sha256=h,strip_boxes=int(count),lower_V=float(v),lower_A=float(a),lower_B=float(b),upper_derivative=float(r),upper_cost=float(m),terminal_boxes=1920,trace_lo_nm_s=lower,trace_hi_nm_s=upper,ceiling_mm_s=mm,gap_um_s=mm*1000-1729775385)
if __name__=='__main__':
    for tag in sys.argv[1:]:
        data=result(tag)
        print(tag,data['strip_boxes'],data['trace_lo_nm_s'],data['trace_hi_nm_s'],data['ceiling_mm_s'],data['gap_um_s'])
