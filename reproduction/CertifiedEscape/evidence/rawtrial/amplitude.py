"""Independent Arb enclosure on the entire neural correction cube.
The hinge derivative is from the right. No sample values enter the proof.
"""
from pathlib import Path
import json,sys,hashlib
from fractions import Fraction as Q
from flint import arb as A,ctx
if not __debug__:raise RuntimeError('Assertions required')
ctx.prec=128
def real(r):return A(r.numerator)/r.denominator
def layer(path):
    v=[A(float(p)) for p in Path(path).read_text().split()]
    assert len(v)==217 and all(p.is_exact() and p.is_finite() for p in v)
    first=[v[3*i:3*i+3]+[v[36+i]] for i in range(12)]
    second=[v[48+12*i:60+12*i]+[v[192+i],v[204+i]] for i in range(12)]
    g=json.load(open('best.json'))
    assert Q(g['span'])==Q(.1)
    h=Q(.1);s0=20*h/(1+20*h);sn=real(20/(1+20*h)**2)
    def bound(box,derivative):
        x,z,s=(real(a).union(real(b)) for a,b in box)
        y=[(a*x+b*z+c*s+d).tanh() for a,b,c,d in first]
        if derivative:dy=[c*(1-m*m)*sn for (_,_,c,_),m in zip(first,y)]
        tot=A(0) if derivative else v[-1]
        for row in second:
            r=(row[12]+sum(a*b for a,b in zip(row,y))).tanh()
            if derivative:r=(1-r*r)*sum(a*b for a,b in zip(row,dy))
            tot+=r*row[13]
        return tot
    def prove(derivative):
        stack=[[(Q(g['x'][0]),Q(g['x'][-1])),(Q(-1),Q(1)),(s0,s0) if derivative else (Q(0),Q(1))]]
        cnt=0
        while stack:
            box=stack.pop()
            val=bound(box,derivative)
            cnt+=1
            if (val>-A(1)/3 if derivative else abs(val)<A(1)/15):continue
            k=max(range(3),key=lambda j:(box[j][1]-box[j][0])*[1,1,2][j])
            l,u=box[k];m=(l+u)/2
            assert u-l>Q(1,2**19) and cnt<300000,(box,val)
            for pair in ((l,m),(m,u)):
                nxt=box.copy();nxt[k]=pair;stack.append(nxt)
        return cnt
    cube=prove(False)
    slope=prove(True)
    print('MATCHED_CUBE',Path(path).stem,hashlib.sha256(Path(path).read_bytes()).hexdigest(),cube,slope,flush=True)
if __name__=='__main__':
    assert len(sys.argv)>1
    for p in sys.argv[1:]:layer(p)
