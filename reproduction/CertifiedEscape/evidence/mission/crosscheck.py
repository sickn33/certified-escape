"""Independent Arb audit of the full-throttle bridge and its dimensional duration."""
from flint import ctx,arb as A
from pathlib import Path
import json
if not __debug__:raise RuntimeError('Assertions required')
ctx.prec=128
def audit():
    R=A('6578.137')*A('140.56362666731277')
    mu=A('398600.44');v=(mu/R).sqrt()
    n=A(3228)/2028;b=A('0.001888')*R**2/(2028*mu);c=A('41.0898635')/v
    T=(n-1)*c/b
    days=T*R/v/86400
    assert days>A('302.273595') and days<A('302.273596')
    k=A(11)/10
    xi=A('6578.137')/R;xa=A('0.99999999')
    qi=1/xi.sqrt();qa=1/xa.sqrt();D=qi-qa
    spiral=A.pi()*D/(2*k)
    # Cover all cosines. No value of a trigonometric function at a grid point is assumed.
    for i in range(-128,128):
        u=(A(i)/128).union(A(i+1)/128)
        q=(qi+qa+D*u)/2
        a=6*k**2*(1-u*u)/q**4+4*k**2*u/(D*q**3)
        assert a*a+k**2*(1-u*u)<(b/n)**2
    ramp=A(3)/2
    for target in [0,5,8,10,12]:
        src=Path('../witness/improved.json' if not target else '../four/path/results/arc%02d.json'%target)
        data=json.loads(src.read_text())
        parts=data['segments'] if target else [data]
        total=sum(A(s['duration']) for s in parts)
        spin=T-total-spiral-ramp
        assert spin>0
        y=A(parts[0]['knots'][0][3])
        # Linear transverse velocity over the fixed-radius ramp.
        for j in range(32):
            t=(A(j)/32).union(A(j+1)/32)
            w=qa+(y-qa)*t
            m=1+b*(total+ramp*(1-t))/c
            assert (1/xa**2-w*w/xa)**2+((y-qa)/ramp)**2<(b/m)**2
    print('BRIDGE_BALL_PASS 256 160 5')
if __name__=='__main__':audit()
