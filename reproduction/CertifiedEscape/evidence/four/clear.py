"""Recover a clock-dependent allowance from a proved strict differential inequality.
All constants, including the network's input file and the replayed bounds, are
interpreted as exact rationals. A second proof of the shifted trace uses Arb.
"""
from pathlib import Path
from fractions import Fraction as Q
import json,math
from report import settings,target,MU,RSOI
import audit4
if not __debug__:raise RuntimeError('Assertions required')
unit=10**6
def underroot(q):return Q(math.isqrt(int(q*unit**2))-1,unit)
def under(q):return Q(int(q*unit)-1,unit)
def interval(w,i):
    # The skip plus the signed contributions of eight diagonal second-layer paths.
    slopes=[w[4*j+i]*w[40+j]*w[56+j] for j in range(8)]
    return w[64+i]+sum(min(t,0) for t in slopes),w[64+i]+sum(max(t,0) for t in slopes)
def bounds(w,p,data):
    T,M,L=[p[k] for k in ('T','M','L')]
    assert T==Q(target(),100) and 0<=p['D']<1 and 0<=p['hh']<1
    assert len(w)==69 and Q(data['rate_hi'])<Q(-1,1000)
    B,J=Q(data['B_lo']),Q(data['dq_lo'])
    assert B>0 and J>0
    lo,hi=interval(w,1)
    g=J+min(0,lo)
    D=max(0,T*hi/M+T*T*max(0,-interval(w,0)[0])/L)
    assert 0<g and 0<=D<1
    return T,B,J,g,D
def check(p,bounds,a,d):
    T,B,J,g,D=bounds
    assert 0<a and 0<=d
    for q in (0,1):
        assert (a+2*d*q+D*q*(a+d*q))**2<2+B+g*q
    shift=T*(a+d)/1000
    assert B>shift>0 and J>T*(a+2*d)/1000
    # Positive x^2 and an unconditional real transverse speed on the shifted graph.
    x2=1-2*(p['L']+T*p['M'])
    assert x2>0 and (B+2-shift)*x2>p['M']**2
    return shift
def prove(tag,data):
    p=settings(target())
    w=[Q(float(x)) for x in Path(tag+'.net').read_text().split()]
    T,B,J,g,D=b=bounds(w,p,data)
    a=underroot(2+B)
    d=under((underroot(2+B+g)-(1+D)*a)/(2+D))
    shift=check(p,b,a,d)
    mm=math.isqrt(int(max(p["threshold"],Q(data["trace"][0][4])-shift)*MU/RSOI*10**12))+1
    assert 0<mm<data['trace'][0][1]
    nodes,tight=audit4.terminal(tag,mm,shift)
    # A too-large initial rate or curvature must fail the exact sign proof.
    for u,v in [(a+Q(1,100),d),(a,d+Q(1,100)),(a,-d-1)]:
        try:check(p,b,u,v)
        except AssertionError:continue
        raise AssertionError('unrejected clearance mutation')
    print('CLOCK_ALLOWANCE',tag,int(a*unit),int(d*unit),mm,nodes,tight,flush=True)
    return dict(shifted_mm_s=mm,linear_1e6=int(a*unit),quadratic_1e6=int(d*unit),
                shifted_arb_nodes=nodes,shifted_within_mm=tight)
if __name__=='__main__':
    import sys
    for t in sys.argv[1:]:
        data=json.loads(Path('results/'+t+'.json').read_text())
        prove(t,data)
