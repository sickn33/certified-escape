"""Tanh at dyadic knots. The only trust in a float conversion is an exact integer check."""
from pathlib import Path
import math
if not __debug__:raise RuntimeError('Assertions required')
N=160
def bracket(j,coeff):
    # x=2*j/512. For k>=N+1 the ratio of successive terms is at most 40/(N+2).
    # D=256**N*N!, U/D is the Taylor sum for exp(x) through order N.
    U=1
    for v in coeff:U=j*U+v
    D=coeff[-1]
    # The first unused term times a geometric majorant, multiplied by D.
    den=256*(N+1)*(N+2-40)
    num=pow(j,N+1)*(N+2)
    B=den*U+num
    assert 0<=j<=20*512 and B>=den*U>=den*D>0
    nl,dl=U-D,U+D
    nh,dh=B-den*D,B+den*D
    lo=max(0.,math.nextafter(nl/dl,-math.inf))
    hi=min(1.,math.nextafter(nh/dh,math.inf)) if j else 0.
    a,b=lo.as_integer_ratio()
    c,d=hi.as_integer_ratio()
    assert a*dl<=b*nl and c*dh>=d*nh and nl*dh<=dl*nh
    assert 0<=lo<=hi<=1 and hi-lo<=4*math.ulp(hi)
    return lo,hi
def build(file='anchors.h'):
    x=1
    coeff=[]
    for k in range(N,0,-1):
        x*=k*256
        coeff.append(x)
    assert x==math.factorial(N)*256**N
    old=-1.
    with Path(file).open('w',encoding='ascii') as f:
        f.write('struct Anchor {double lo,hi;};\nstatic constexpr Anchor anchors[] = {\n')
        for j in range(20*512+1):
            lo,hi=bracket(j,coeff)
            assert old<=hi
            old=hi
            f.write('{'+lo.hex()+','+hi.hex()+'},\n')
        f.write('};\nstatic_assert(sizeof(anchors)/sizeof(Anchor)==10241);\n')
    print('ANCHOR_PROOF',N,20*512+1,flush=True)
if __name__=='__main__':build()
