"""Independent Arb evaluation of the two-corner exclusion on the actual inlet.
The constants and inlet construction are shared with the 4D checker.
"""
from pathlib import Path
from fractions import Fraction as Q
import hashlib,sys
from flint import arb as A,ctx
from sections import settings,slabs
from report import edges
if not __debug__:raise RuntimeError('Assertions required')
ctx.prec=192
tests={5:832313,8:929699,10:992295,12:1053862}
def q(a):return A(a.numerator)/a.denominator
def test(i,mm):
    model=settings(i)
    a,L,T,M,S=[q(model[k]) for k in ('a','L','T','M','S')]
    v=slabs(i)[-1]
    assert v[1]==1 and v[0]==Q(255,256)
    e=q(v[2]+v[3])
    f=q(v[2]+v[3]+v[4])
    if Path('horizon').exists() and i==int(Path('horizon').read_text()):
        w=[Q(float(t)) for t in edges().splitlines()[-1].split()]
        assert w[0]==0 and w[2]==1
        assert w[3]+w[4]>=v[2]+v[3] and sum(w[3:])>=sum(v[2:])
    R=A('6578.137')*A('140.56362666731277')
    scale2=A('398600.44')/R
    b=A('0.001888')*R/(2028*scale2)
    c=A('41.0898635')/scale2.sqrt()
    m=20*b*T/(S*c)
    k=T**2/L
    slope=T/M
    cap=(A(mm)/10**6)**2/scale2
    h=cap-4*T**2
    assert (e>f>0 and m>1 and h>e and k>slope
            and k*(e+1/a)>m and slope*(h+1/a)<1
            and (cap+1)*slope+b*T/A(2).sqrt()<1)
    def energy(x):return x-m*(x-f)
    def first(x):return energy(x)+2*T*b*(x+2/a).sqrt()+4*T**2
    def last(x):return energy(x)+2*T*b*(cap+2).sqrt()-4*T**2
    # m_r is the radial coefficient. If cap is feasible it must be
    # at least last-cap but no larger than (cap-first)/C for each x.
    def impossible(x):
        return last(x)-cap>(cap-first(x))/(k*(x+1/a)-1)
    return impossible(e) and impossible(h) and first(h)>cap
if __name__=='__main__':
    for i,mm in tests.items():
        assert test(i,mm)
        assert not test(i,mm+1000)
        print('ARB_AFFINE_CHECK',i,mm,'overclaim rejected')

