"""Independent clock family proof. The first index is a local time powers index."""
from powbase import *
def deriv(x):
    assert x.degree()>=0 and all(i%S<=10 for i,z in enumerate(x.coeffs()) if z)
    return P([v*(i%S) for i,v in enumerate(x.coeffs())][1:])
def at_end(x):
    a=x.coeffs()
    return P([sum(a[i:i+S],Q(0)) for i in range(0,len(a),S)])
def data():
    z=json.loads(gzip.decompress(Path('results/paths-20-48.json.gz').read_bytes()))
    assert len(z)==29
    return {i:[(rat(s['duration']),[[rat(f) for f in p] for p in s['knots']]) for s in z[str(i)]] for i in range(20,49)}
def test(z,j,subset=None):
    rows=[z[i] for i in range(j,j+5)]
    N=192
    for m,parts in enumerate(rows):
        (d,a),(t,e)=parts
        assert t==Q(j+m,400) and len(a)==len(e)==N+1
        assert a[0][0]==Q(99999999,10**8) and a[0][1]==0
        assert a[-1][1]==e[0][1]==0 and a[-1][0]==e[0][0] and a[-1][3]==e[0][3]
        assert e[-1][0]==1
    time=(4*lam+j)/400
    d=spread(fit([item[0][0] for item in rows]))
    certify(d,0,4)
    certify(Q(14,25)-time-d,0,4)
    w0=spread(fit([item[0][1][0][3] for item in rows]))
    certify(w0-Q(3,2),0,4)
    certify(Q(1667,1000)-w0,0,4)
    # Enclose the radial, angular and mass cost of the ramp by three independent rationals.
    p=Q(10**8,99999999)
    assert 1<p<Q(3,2)**2 and p*(Q(1667,1000)**2-p)<Q(89,50)
    assert Q(667,1000)*Q(2,3)<Q(9,20)
    assert 1+b*Q(103,50)/c<Q(1066,1000)
    assert Q(1066,1000)**2*(Q(89,50)**2+Q(9,20)**2)<b*b
    total=0
    for k,H in enumerate([d/N,time/N]):
        for i in (range(N) if subset is None else subset):
            pieces=[one_piece(way[i],way[i+1],D/N) for parts in rows for D,way in [parts[k]]]
            x=tensor([t[0] for t in pieces]);w=tensor([t[1] for t in pieces])
            p=deriv(x)
            certify(x-Q(6378137,1000)/R,5,4)
            certify(w,3,4)
            if k==0:certify(1-x,5,4)
            elif i==0:
                assert all(not t for t in p.coeffs()[::S])
                certify(P(p.coeffs()[1:]),3,4)
            else:certify(p,4,4)
            # Multiply inverse accelerations by X²H².
            m=Q(10000001,10**7)+b/c*((N-i-tau)*H+(time if k==0 else 0))
            r=x**2*deriv(p)+H**2-x*(w*H)**2
            s=(x*deriv(w)+w*p)*x*H
            f=b**2*(H*x)**4-m**2*(s**2+r**2)
            deg=48 if k==0 else 30
            certify(f,28,deg)
            total+=(deg+1)*29
            if k==1 and i+1==N:
                h=(j+4*tau)/(400*N)
                s=(j+4*tau-20)/28
                low=(816960+215815*s-11308*s**2+2258*s**3)/1000
                certify((mu*10**6)*(at_end(p)**2+(at_end(w)**2-2)*h**2)-R*(low*h)**2,10,0)
    return total
if __name__=='__main__':
    z=data()
    q=0
    for j in range(20,48,4):
        q+=test(z,j)
        print('ALTERNATE_TILE',j,j+4,q,flush=True)
    print('ALTERNATE_RANGE',7*384,q)
