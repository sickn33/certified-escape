"""Construct small integer-rational witnesses for history.py. Only the latter is trusted."""
from history import *
BEX=B
from design import design
import numpy as np
from numpy.polynomial import polynomial as G
def quantize(v,scale=10**14):return Q(round(float(v)*scale),scale)
def convert(x,knobs):
    x=Q(x)
    h,k0,A,B=[quantize(v,10**6) for v in knobs]
    j=Q(17,10)
    if not good(j,h):
        lo=17000;hi=25000
        assert good(Q(hi,10000),h)
        while hi-lo>1:
            m=(hi+lo)//2
            if good(Q(m,10000),h):hi=m
            else:lo=m
        j=Q(hi,10000)
    jmin=j
    k=Poly([k0,A,B])
    g=(1+x+x*x)*k*k-(1+x)/x**2
    # Formal series solving the enhanced adjoint equation. Only solve() is trusted.
    kh=np.asarray(list(map(float,k.v)))
    gh=np.asarray(list(map(float,g.v)))
    sf=[1.]
    cl=float(BEX/(Q("1.008")+Q(".032")*h)*(1+x)*h**4/2)
    for i in range(19):
        G0=G.polymul(kh,sf)
        G0=G0/np.arange(1,len(G0)+1)
        tmp=G.polyadd(G.polymul(sf,sf),np.r_[0.,float(h*h)*G.polymul(G0,G0)])
        r=np.zeros(i+1);r[0]=1.
        for j in range(1,i+1):
            r[j]=((tmp[j] if j<len(tmp) else 0)-np.dot(r[1:j],r[j-1:0:-1]))/2
        a0=G.polymul(G0,G0)
        div=np.zeros(i)
        for j in range(i):div[j]=(a0[j] if j<len(a0) else 0.)-np.dot(r[1:j+1],div[j-1::-1] if j else [])
        val=-float(h*h)*G.polymul(gh,sf)[i]-(cl*div[-1] if i else 0.)
        sf.append(val/((2*i+3)*(2*i+2)))
    a=[quantize(v,10**15) for v in sf]
    z=Poly([0,1])
    F=Poly(a)
    H=Poly([v/(i+1) for i,v in enumerate((F*k).v)])
    m=F*F+h*h*z*H*H
    grid=np.linspace(0,1,128)
    vals=np.sqrt(G.polyval(grid,list(map(float,m.v))))
    coeff=list(map(quantize,G.polyfit(grid,vals,10)))
    U=Poly(coeff)
    e=(U*U-m).min()
    if e<0:
        assert U.min()>Q(1,2)
        coeff[0]+=Q(1,10**13)+quantize(-e/(2*U.min()))
    U=Poly(coeff)
    cf=6*F.diff()+4*z*F.diff().diff()+h*h*g*F
    residual=(2*U*cf+h**4*z*(1+x)*H*H*(BEX/(Q('1.008')+Q('.032')*h))).min()
    if residual<0:
        inc=Q(1,10**13)+quantize(-residual/6)
        a[1]+=inc
        coeff[0]+=inc*10
    raw=[x,h,jmin,k.v,a,coeff]
    out=json.loads(json.dumps(raw,default=str))
    solve(out)
    return out
if __name__=='__main__':
    win=[]
    xs=list(map(Q,['.945','.95','.955','.96','.965','.97','.971','.972','.973','.974','.975','.976','.977','.978','.979','.98','.981','.982','.983','.984','.985','.986','.987','.988','.989','.99','.991','.992','.993','.994','.995','.996','.997','.998','.999','.9995','.9998','.99995']))
    for i,x in enumerate(xs):
        mid=(float(x)+float(xs[i+1] if i+1<len(xs) else 1))/2
        k=design(mid)
        row=convert(x,k[1:5]);win.append(row)
    Path('past.json').write_text(json.dumps(win,indent=1)+'\n')
