"""Exact outer approximation of the space-time domain for one prescribed deadline."""
from radius import *
from fractions import Fraction
from pathlib import Path
import math
COUNT=256
def target():
    i=int(Path('horizon').read_text())
    assert 2<=i<=17
    return i
@lru_cache(None)
def settings(i):
    d=table(i)
    a,E0,K,T,force=d['a'],d['E0'],d['K'],d['T'],d['force']
    G=d['steps'][-1][-2]
    L=(1-a*a)/2
    M=T*force;hh=16*T/25;S=hh/(1+hh)
    A=(G+E0+Q(4,3)*K*T+Q(2,3)*T*T)
    assert Q(4,5)<a<1 and G==3 and A*T*T<=2*L<1
    assert 0<S<1 and E0>=energy(a)>1
    D=ceil((d['E']+G)*T*T/(2*L)-1)
    assert 0<=D<1 and 2*L+2*T*M<1
    assert K*K>=E0+2/a
    assert force>=E0+G+2*K*T+Q(4,3)*T*T
    threshold=1+4*T*(K+2*T)
    t2=RSOI**3/MU/86400**2
    assert Q('16.29975859')**2<t2<Q('16.29975860')**2
    return dict(a=a,T=T,L=L,M=M,S=S,E0=E0,K=K,D=D,hh=hh,threshold=threshold,scalar=d['E'])
from history import lines
from lift import augmented
@lru_cache(None)
def extra():
    import json
    candidates=json.loads(Path('polished.json').read_text())
    return [augmented(row) for row in candidates]
from deficit import calc
@lru_cache(None)
def adjoints():
    import json
    candidates=json.loads(Path('accepted.json').read_text())
    assert len(candidates)==96 and [a[1] for a in candidates]==list(range(128,224))
    return candidates
def plane(lo,hi,d):
    L,S=d["L"],d["S"]
    assert S/(20*(1-S))<=Q(".008")
    xl=down(1-2*L*hi,10**13)
    xh=down(1-2*L*lo,10**13)+Q(1,10**13)
    assert Q(".945")<=xl<xh
    # Rational secant of (1-2Lr)^(-1/2), lower tangent to the same function.
    v0=root_up(1/(1-2*L*lo));v1=root_up(1/(1-2*L*hi))
    t=(v1-v0)/(hi-lo);t0=v0-t*lo
    mid=(hi+lo)/2;f=root_up(1/(1-2*L*mid))
    assert f>0 and t>0
    opts=[(min(d["E0"],energy(xl)),Q(0),Q(0))]
    # A finite row may be chosen by an approximate score. Validity is exact.
    best=[];new=[]
    original=lines()
    active= Q(1,2)<=lo and hi<=Q(7,8)
    if active:assert S/(20*(1-S))<=Q('.004') and d['T']<=Q('.12')
    certified=[]
    if active:
        index=int(lo*COUNT)
        assert lo*COUNT==index and hi*COUNT==index+1
        assert d['T']*100==target()
        row=adjoints()[index-128]
        certified=[calc(row,target(),index,xl,xh)]
    for ix,(a,j,A,D,C) in enumerate(original+(extra() if active else [])+certified):
        if a>xl:continue
        # The tangent to n-1 at u=1 can be negative, which remains safe
        # because max(0,tangent) is still a lower bound.
        H=C/(xh)*S/(20*(1-S)**2)
        w0=(A+D)*t0-D+H*S
        wr=(A+D)*t;wu=-H
        # Increase the intercept at a clipped row if j is larger.
        w0+=max(Q(0),j*v0-(w0+wr*lo+wu),j*v1-(w0+wr*hi+wu))
        vmin=w0+wr*lo+wu;vmax=w0+wr*hi
        assert Q(0)<vmin<=vmax
        m=vmin+vmax
        plane=(m*w0-vmin*vmax-3*f+f**3,m*wr-2*L*f**3,m*wu)
        (best if ix<len(original) else new).append(plane)
    opts+=best
    # Choose one entire majorizing plane per closed slab.
    def score(p):return float(p[0])+float(p[1])*float(mid)+float(p[2])*.96
    old=min(opts,key=score)
    def below(p):
        return all(p[0]+p[1]*t+p[2]*u<=old[0]+old[1]*t+old[2]*u for t in (lo,hi) for u in (0,1))
    if not active:return old
    old=min([old]+[p for p in new[:-1] if below(p)],key=score)
    return min([old]+[p for p in new[-1:] if below(p)],key=score)
@lru_cache(None)
def slabs(i):
    d=settings(i)
    out=[]
    for j in range(COUNT):
        lo,hi=Q(j,COUNT),Q(j+1,COUNT)
        out.append((lo,hi,*plane(lo,hi,d)))
    return out
def sections():
    i=target()
    return [(0,'J',*r) for r in slabs(i)]
def upward(q):
    v=float(q)
    if Q(v)<q:v=math.nextafter(v,math.inf)
    assert Q(v)>=q
    return v
def config():
    keys='T L M S E0 K D hh'.split()
    d=settings(target())
    lower=[-upward(-d[k]) for k in keys]
    upper=[upward(d[k]) for k in keys]
    assert all(0<=a<=b for a,b in zip(lower,upper))
    return ' '.join(map(str,[j for pair in zip(lower,upper) for j in pair]))+'\n'
if __name__=='__main__':
    print(target(),{k:float(v) for k,v in settings(target()).items()})
    print(config())
