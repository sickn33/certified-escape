"""Independent acceptance of the localized inlet, including tests after mutations."""
import copy
from fractions import Fraction as Q
from math import isqrt
from sections import adjoints,slabs,target,settings
from previous import slabs as before
from deficit import calc
from alternate_proof import verify
from negative4 import rejects
if not __debug__:raise RuntimeError('Assertions required')
def ends(L,j):
    m=10**13
    def r(i):
        d=1-2*L*Q(i,256)
        x=Q(isqrt(int(d*m*m)),m)
        assert x*x<=d<(x+Q(1,m))**2
        return x
    return r(j+1),r(j)+Q(1,m)
def check():
    h=target()
    d=settings(h);L=d['L'];rows=adjoints()
    assert len(rows)==96 and d['S']/(20*(1-d['S']))<=Q('.004')
    for j,row in enumerate(rows,128):
        span=ends(L,j)
        assert calc(row,h,j,*span)==verify(row,h,j,*span)
    for which,k,val in [('radius-contact',3,2*10**14),('moment',4,-10**15),
                        ('tangent',5,-10**14),('slope',6,1),('support',7,0)]:
        row=copy.deepcopy(rows[0]);row[k][0]=val
        for f in (calc,verify):
            rejects('inlet-'+which+'-'+f.__name__,lambda:f(row,h,128,*ends(L,128)))
    old=before(h);current=slabs(h)
    assert len(current)==len(old)==256 and current[-1]==old[-1]
    count=0
    for j,((l,t,c,r,s),(L1,T,C,R,S)) in enumerate(zip(current,old)):
        assert l==L1==Q(j,256) and t==T==Q(j+1,256)
        assert all(c+r*x+s*v<=C+R*x+S*v for x in (l,t) for v in (0,1))
        if (c,r,s)!=(C,R,S):
            assert 128<=j<224
            count+=1
    assert 0<count<=96
    print('LOCALIZED_SUPPORT',h,len(rows),'improved',count,'unchanged face',flush=True)
if __name__=='__main__':check()
