"""Exact one-sided bound on the reference grid slope on the outgoing test arc.
Enclose x and z by their endpoints and restrict each tensor Bernstein patch.
"""
import json,hashlib
from pathlib import Path
from math import isqrt
from fractions import Fraction as Q
from orthogonal import parse,arc
if not __debug__:raise RuntimeError('No optimized mode')
def grid():
    wire=Path('best.json').read_bytes()
    assert hashlib.sha256(wire).hexdigest()=='3ee48af8a2be0b887d118162129c6c21f06d72299cb1989dcdcfd2d15eb24aa9'
    f=json.loads(wire)
    X,Z=[list(map(Q,f[key])) for key in ('x','z')]
    assert len(X)==19 and len(Z)==21 and Q(f['span'])==Q(.1)
    assert all(c<d for g in [X,Z] for c,d in zip(g,g[1:]))
    slopes=[[(Q(c)-Q(d))/Q(.1) for c,d in zip(a,b)] for a,b in zip(f['H'],f['U'])]
    assert len(slopes)==37 and all(len(r)==41 for r in slopes)
    return X,Z,slopes
def frame(X,a,b):
    assert X[0]<=a<=b<=X[-1]
    result=[]
    for i,(l,r) in enumerate(zip(X,X[1:])):
        if r<a or l>b:continue
        c=(max(l,a)-l)/(r-l)
        d=(min(r,b)-l)/(r-l)
        result.append((i,c,d))
    assert result
    return result
def bound(row,c,d):
    # Polar form of the degree-two interpolant through nodes 0,1/2,1.
    v0,v1,v2=row
    f=4*v1-3*v0-v2;g=2*(v0-2*v1+v2)
    return v0+c*(f+c*g),v0+f*(c+d)/2+g*c*d,v0+d*(f+d*g)
def check():
    X,Z,D=grid()
    ref=json.load(open('improved.json'))
    rows=parse(ref['knots'],5)
    assert len(rows)==4097
    h=Q(ref['duration'])/4096;assert h>0
    count=0;worst=Q(1)
    def root(a):
        u,w=a[1],a[3]
        assert u>0 and w>0
        z2=u*u/(u*u+w*w);r=10**14
        s=isqrt(int(z2*r*r))
        assert Q(s*s,r*r)<=z2<Q((s+1)**2,r*r)
        return Q(s,r),Q(s+1,r)
    for k in range(2842,4096):
        a,b=rows[k:k+2]
        x,p,f,w,g=arc(a,b,h)
        assert p.pos() and w.pos() and (w*f-p*g).pos(),k
        for i,u,v in frame(X,a[0],b[0]):
            for j,c,d in frame(Z,root(a)[0],root(b)[1]):
                yz=[bound(row[2*j:2*j+3],c,d) for row in D[2*i:2*i+3]]
                val=max(max(bound(col,u,v)) for col in zip(*yz))
                gap=-Q('3.45')-Q('3.1')*(k+1-2842)/1254-val
                assert gap>0,(k,i,j,float(gap))
                worst=min(worst,gap)
                count+=1
    print('TENSOR_SLOPE',count,'strict_surplus_ppb',int(worst*10**9))
if __name__=='__main__':check()
