"""Initial set and terminal section of the exact mass rescaling."""
from cert import *
from guardproof import verify
def normal(tag):
    verify()
    assert Q(711,100000)<R0/RSOI<Q(712,100000)
    assert Q(3228,2028)>1
    d=json.loads(Path('best.json').read_bytes())
    X,Z=[list(map(Q,d[k])) for k in ('x','z')]
    assert 0<X[0]<Q('6378.137')/RSOI<R0/RSOI<X[1]<1<X[-1]
    assert Z[0]==-1 and Z[10]==0 and Z[-1]==1 and Q(d['span'])>0
    assert all(a<b for row in [X,Z] for a,b in zip(row,row[1:]))
    margin,b,hi,lo=invoke(['./normalized',tag+'.net']).split()
    assert int(b)==960 and float(margin)>0 and 0<float(lo)<=float(hi)
    def fl(e,scale):
        return math.isqrt(int(Q(float(e))*MU/RSOI*scale**2*10**6))
    lower=fl(lo,10**9);upper=fl(hi,10**9)+1
    assert 0<upper-lower<=2
    return (lower,upper,fl(hi,1000)+1)
if __name__=='__main__':
    assert normal('zero')[2]==1735461 and not any(map(float,Path('zero.net').read_text().split()[204:]))
    for tag in sys.argv[1:]:print(tag,*normal(tag))
