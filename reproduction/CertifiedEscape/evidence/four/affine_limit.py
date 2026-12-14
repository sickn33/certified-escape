"""Lower bound for every affine residual on the timed domain.

No training, optimization, or neural weights. See AFFINE.md for the two
scalar cuts. All comparisons are rational. Square roots use integer floors.
"""
from fractions import Fraction as Q
from math import isqrt
from sections import plane,settings,COUNT,MU,RSOI
if not __debug__:raise RuntimeError('Assertions required')
def sqrt_pair(w):
    n=10**30
    lo=Q(isqrt(w.numerator*n*n//w.denominator),n)
    hi=lo+Q(1,n)
    assert 0<lo and lo**2<=w<hi**2
    return lo,hi
def down(w):return sqrt_pair(w)[0]
b=Q('.001888')*RSOI**2/(2028*MU)
c2=Q('41.0898635')**2*RSOI/MU
def inputs(i):
    p=settings(i)
    a,T,L,M,S=[p[k] for k in ('a','T','L','M','S')]
    assert COUNT==256 and a>0 and 1-2*L==a*a
    v,dr,du=plane(Q(255,256),Q(1),p)
    J=v+dr
    J1=J+du
    K=T*T/L
    F=M/T
    lo,hi=sqrt_pair(c2)
    lam=20*b*T/(lo*S)
    assert 1<20*b*T/(hi*S)<lam
    assert 0<J1<J and K>1/F and K*(J+1/a)>lam
    return a,T,K,F,lam,J,J1
def prove(q,params):
    a,T,K,F,lam,J,J1=params
    Z=Q(q,1000)**2*RSOI/(MU*10**6)
    H=Z-4*T*T
    if not (J<H and F>H+1/a and 1-(Z+1)/F>b*T/down(Q(2))):return False
    def A(v):return (1-lam)*v+lam*J1
    def C(v):return K*(v+1/a)-1
    def f0(v):return 2*b*T*down(v+2/a)+4*T*T
    f1=2*b*T*down(Z+2)-4*T*T
    # Values of the concave function after eliminating the r-coefficient.
    def lower(v):return (1+C(v))*(A(v)-Z)+f0(v)+C(v)*f1
    return lower(J)>0 and lower(H)>0 and A(H)+f0(H)>Z
def direct(i):
    p=inputs(i)
    lo,hi={5:(820000,832401),8:(910000,929827),10:(970000,992468),12:(1025000,1054103)}[i]
    assert prove(lo,p) and not prove(hi,p)
    while hi>lo+1:
        m=(lo+hi)//2
        if prove(m,p):lo=m
        else:hi=m
    assert prove(lo,p) and not prove(lo+1,p)
    return lo
if __name__=='__main__':
    for i in (5,8,10,12):
        print('AFFINE_FLOOR_MM_S',i,direct(i))

