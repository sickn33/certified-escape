"""Assemble the speed band. Requires the strict graph, its mass transport, and the launch bridge."""
import hashlib,sys,subprocess
from boxes import R,json,Path,check as integer_check,table
from fractions import Fraction
from math import floor,ceil,isfinite
if not __debug__:raise RuntimeError('Assertions required')
def digest(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def speed_band(A,K,m):
    L=R('1729.774')-991*m+650*m*m
    U=R(A,1000)-K*m
    return L,U
def target(A,K,top):
    mt=R(top,10**6)
    assert top==4451 and 991-K>1300*mt
    elapsed=R('41.0898635')/(R('.001888')*86400)
    assert 299<elapsed*(1200-2028*mt)<300 and 302<1200*elapsed<303
    monthly=[]
    for days in (300,301,302,303):
        m=max(R(0),(1200-days/elapsed)/2028)
        assert 0<=m<=mt
        L,U=speed_band(A,K,m)
        assert 0<L<U
        monthly.append([days,floor(L*10**6),ceil(U*10**6)])
    l,u=speed_band(A,K,mt)
    diff=u-l
    assert 0<diff<R('.5')
    return monthly,ceil(diff*10**9)
def measure(tag,k,upper,slope,top=4451):
    assert isinstance(k,int) and 0<k<=250 and isinstance(upper,int) and isinstance(slope,int)
    assert 1729774<upper<=1730000 and 0<slope<991
    monthly,diff=target(upper,slope,top)
    table(tag)
    raw=Path('grid.in').read_bytes()
    def call(name,*more):
        proc=subprocess.run(['./'+name,tag+'.net',tag+'.patch',*map(str,more)],input=raw,capture_output=True)
        assert proc.returncode==0,(name,proc.stderr[-250:])
        return proc.stdout.decode().split()
    a=call('contact')
    assert a[:3]==['PATCH','0','84'] and len(a)==8
    n,l,o=map(int,a[3:6])
    assert n+84==2*l and o==0 and l>0 and float(a[6])>0>float(a[7]) and all(isfinite(float(v)) for v in a[6:])
    b=call('envelope',k,upper,slope,top)
    assert b[:5]==['ENVELOPE',*map(str,(k,upper,slope,top))] and len(b)==8
    r,s=map(int,b[5:7]);assert r+10==2*s and s>0 and isfinite(float(b[7])) and float(b[7])<0
    count,margin=integer_check(tag,k,upper,slope,top)
    assert 0<count<25000 and margin<0
    return dict(tag=tag,sha256=digest(tag+'.net'),patch_sha256=digest(tag+'.patch'),
        dataset=digest('family.json'),transport_ppm=k,intercept_mm_s=upper,loss_m_s=slope,
        upper_parameter_ppm=top,upper_width_nm_s=diff,contact_nodes=n,trace_nodes=r,integer_nodes=count,
        milestones_days_um_s=monthly)
if __name__=='__main__':
    print(json.dumps(measure(sys.argv[1],*map(int,sys.argv[2:])),sort_keys=True,indent=2))
