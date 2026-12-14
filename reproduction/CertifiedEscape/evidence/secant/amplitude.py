"""Independent Arb enclosure on the entire neural correction cube.
The hinge derivative is from the right. Adaptive boxes prove both uniform statements.
An optional interior point tests whether a stronger proposed symmetric constraint fails.
"""
from pathlib import Path
import json,sys,hashlib
from fractions import Fraction as Q
from flint import arb as A,ctx
if not __debug__:raise RuntimeError('Assertions required')
ctx.prec=128
def real(r):return A(r.numerator)/r.denominator
def layer(path,range_check=False,extended=False):
    assert not extended or range_check
    loss=691 if extended else 681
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
    def centered(box):
        # Gradient enclosure on the convex box by reverse differentiation.
        coord=[real(l).union(real(h)) for l,h in box]
        mid=[real((l+h)/2) for l,h in box]
        y=[(a*coord[0]+b*coord[1]+c*coord[2]+d).tanh() for a,b,c,d in first]
        w=[A(0) for _ in first]
        for row in second:
            r=(row[12]+sum(a*b for a,b in zip(row,y))).tanh()
            dr=row[13]*(1-r*r)
            for i,c in enumerate(row[:12]):w[i]+=dr*c
        g=[a*(1-b*b) for a,b in zip(w,y)]
        gradient=[sum(d*row[j] for d,row in zip(g,first)) for j in range(3)]
        at_mid=bound([((l+h)/2,(l+h)/2) for l,h in box],False)
        return at_mid+sum(slope*(q-p) for slope,p,q in zip(gradient,mid,coord))
    if range_check:
        assert Q(loss,10000)+Q(1,20)<Q(2,15)
        assert Q(75,1000)-Q(loss,10000)-Q(45,10000)>=Q(7,5000)
    def accepted(val):
        if range_check:return val>-A(loss)/10000 and val<A(1)/20
        return abs(val)<A(1)/15
    def prove(derivative):
        stack=[[(Q(g['x'][0]),Q(g['x'][-1])),(Q(-1),Q(1)),(s0,s0) if derivative else (Q(0),Q(1))]]
        cnt=0
        while stack:
            box=stack.pop()
            val=bound(box,derivative)
            cnt+=1
            if (val>-A(1)/3 if derivative else accepted(val)):continue
            if not derivative and range_check:
                tight=centered(box)
                if accepted(tight):continue
                if tight<-A(loss)/10000 or tight>A(1)/20:raise AssertionError((box,tight))
            k=max(range(3),key=lambda j:(box[j][1]-box[j][0])*[1,1,2][j])
            l,u=box[k];m=(l+u)/2
            assert u-l>Q(1,2**19) and cnt<300000,(box,val)
            for pair in ((l,m),(m,u)):
                nxt=box.copy();nxt[k]=pair;stack.append(nxt)
        return cnt
    if range_check:
        if extended:
            # The first contact of each restart in the entry obstruction has
            # 0.99999999=x, z=p/hypot(p,w), 0.54<w<0.55 and 1.03<n<1.04.
            # Enclose whole slabs containing both of those points.
            mu=Q('398600.44');radius=Q('6578.137')*Q('140.56362666731277')
            b=Q('.001888')*radius**2/(2028*mu)
            c2=Q('41.0898635')**2*radius/mu
            assert Q('.03')**2*c2<b*b and (b*Q('1.14'))**2<Q('.04')**2*c2
            assert Q(3,8)==Q('.03')/Q('.08') and Q(4,9)==Q('.04')/Q('.09')
            # check.py in the entry folder proves T in (1,1.14), w in (0.54,0.55).
            for p,lo,hi in [(Q('-.152'),Q(-28,100),Q(-26,100)),(Q('-.0945'),Q(-18,100),Q(-16,100))]:
                assert p<0 and lo<hi<0
                assert hi**2<p*p/(p*p+Q('.55')**2)<p*p/(p*p+Q('.54')**2)<lo**2
                x=Q('0.99999999')
                tiles=0
                todo=[[(x,x),(lo,hi),(Q(3,8),Q(4,9))]]
                while todo:
                    bb=todo.pop();tiles+=1
                    limit=-A(681)/10000
                    if bound(bb,False)>limit or centered(bb)>limit:continue
                    j=max((1,2),key=lambda k:bb[k][1]-bb[k][0])
                    a,b=bb[j];m=(a+b)/2
                    assert tiles<100000 and a<b and b-a>Q(1,2**22)
                    for sub in [(a,m),(m,b)]:
                        tile=bb.copy();tile[j]=sub;todo.append(tile)
                print('ENTRY_RANGE',lo,hi,tiles)
        box=[(n,n) for n in (Q(1),Q(8,25),Q(13,40))]
        assert all(Q(g['x'][0])<=r<=Q(g['x'][-1]) for r in box[0])
        val=bound(box,False)
        if Path(path).stem=='c18':
            assert not extended and range_check
            assert -A(68086)/1000000<val<-A(68085)/1000000 and val<-A(1)/15
        if Path(path).stem=='c22':
            assert extended and -A(68899)/1000000<val<-A(68898)/1000000 and val<-A(681)/10000
        if val<-A(1)/15:print('SYMMETRIC_BUDGET_EXCEEDED',Path(path).stem,val,flush=True)
    cube=prove(False)
    slope=prove(True)
    print('MATCHED_RANGE' if range_check else 'MATCHED_CUBE',Path(path).stem,hashlib.sha256(Path(path).read_bytes()).hexdigest(),cube,slope,flush=True)
if __name__=='__main__':
    assert len(sys.argv)>1
    extended=sys.argv[1]=='--extended'
    broad=sys.argv[1]=='--range' or extended
    assert len(sys.argv)>int(broad)+1
    for p in sys.argv[int(broad)+1:]:layer(p,broad,extended)
