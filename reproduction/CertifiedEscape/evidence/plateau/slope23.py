"""Partial dry secant deficit at a=23/100 along all 1254 outgoing arcs.
Uses the actual grid including its hinge. Accepts the base network with
or without clamping s to its hinge value on the plateau. All enclosures
are Arb balls. The dry speeds themselves play no role in this computation.
"""
from slope import arc_bounds,A,ctx,Q,exact
from grid import DIGEST
import json,sys,hashlib
from pathlib import Path
if not __debug__:raise RuntimeError('Assertions required')
ctx.prec=168
def ball(x):
    y=A(float(x))
    assert y.is_exact()
    return y
def parabola(a,b,c,t):
    return a+t*(4*(b-a)-(c-a)+t*2*((c-b)-(b-a)))
def representation(net,plateau):
    raw=Path('best.json').read_bytes()
    assert hashlib.sha256(raw).hexdigest()==DIGEST
    obj=json.loads(raw)
    h=ball(obj['span']);a=exact(Q(23,100))
    assert 0<h<a
    xs,zs=[[ball(t) for t in obj[c]] for c in ('x','z')]
    assert len(xs)==19 and len(zs)==21
    mat=[[ball(w)-ball(u) for w,u in zip(row,low)] for row,low in zip(obj['H'],obj['U'])]
    assert len(mat)==37 and all(len(r)==41 for r in mat)
    def grid(x,z):
        assert xs[0]<x<xs[-1] and zs[0]<z<zs[-1]
        def tabs(X,t):
            assert all(l<r for l,r in zip(X,X[1:]))
            for i,(l,r) in enumerate(zip(X,X[1:])):
                if t<l or t>r:continue
                yield 2*i,(t-l)/(r-l)
        values=[]
        for i,u in tabs(xs,x):
            for j,v in tabs(zs,z):
                vals=[parabola(*row[j:j+3],v) for row in mat[i:i+3]]
                values.append(parabola(*vals,u))
        w=values[0]
        for q in values[1:]:w=w.union(q)
        return w
    weights=[ball(w) for w in Path(net+'.net').read_text().split()]
    assert len(weights)==217
    def neural(x,z,s):
        y=[x,z,s];d=[A(0),A(0),A(20)]
        k=0
        for n in (3,12):
            assert len(y)==n
            out=[];tang=[]
            for j in range(12):
                row=weights[k+n*j:k+n*(j+1)]
                arg=weights[k+12*n+j]+sum(r*q for r,q in zip(row,y))
                val=arg.tanh()
                out.append(val)
                tang.append((1-val**2)*sum(r*q for r,q in zip(row,d)))
            y,d=out,tang
            k+=12*n+12
        assert k==204
        return [sum(r*q for r,q in zip(weights[204:216],u)) for u in (y,d)]
    q=h if plateau else a
    s=q/(q+exact(Q(1,20)))
    def deficit(x,z):
        base,der=neural(x,z,A(0))
        end,_=neural(x,z,s)
        return grid(x,z)*(1/a-1/h)+(end-base)/a-der
    return deficit
def verify(tag):
    out=[]
    both=[representation(tag,b) for b in (False,True)]
    for k,x,z in arc_bounds(json.load(open('improved.json'))):
        values=[f(x,z) for f in both]
        def lo(p):return int((p.lower()*10**8).floor().unique_fmpz())
        out.append([k]+[w for p in values for w in (lo(p),-lo(-p))])
    assert len(out)==1254
    for j,key in ((1,'ordinary'),(3,'clamped')):
        bounds=min(r[j] for r in out),max(r[j+1] for r in out)
        print('SECANT_023',tag,key,len(out),*bounds,'scale=1e8')
        assert bounds[0]>22250000
if __name__=='__main__':verify(sys.argv[1])
