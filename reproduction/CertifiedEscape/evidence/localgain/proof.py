"""Verify the angular correction and speed ceilings. The strict network and shift are separate prerequisites."""
from integer_tent import R,U,Section,Path,json,hashlib,isqrt,sys
import subprocess
if not __debug__:raise RuntimeError('Assertions required')
target=1729775385000
def days(ppm):
    return R('41.0898635')*(1200-2028*R(ppm,10**6))/(R('.001888')*86400)
def call(*args):
    return subprocess.check_output(args,input=Path('grid.in').read_bytes()).split()
def contact(tag):
    status,sigma,n,t,live,out,low,rate=call('./tent',tag+'.net','1')
    assert status==b'TENT' and int(sigma)==1 and int(n)==360
    assert int(t)+int(n)==2*(int(live)+int(out)) and min(int(live),int(out))>0
    assert 0<R(float(low)) and R(float(rate))<R('-.001')
    return dict(roots=int(n),nodes=int(t),tested_leaves=int(live),outside=int(out),lower_y=float(low),rate_max=float(rate))
def fixed(tag,ppm,strict=False):
    assert isinstance(ppm,int) and 0<=ppm<=5000
    def get(mode):
        n,h,l=call('./section',tag+'.net',str(mode),str(ppm),str(int(strict)))
        assert int(n)==960
        lo,hi=R(float(l)),R(float(h))
        assert 0<lo<=hi
        return lo,hi
    pairs=[get(i) for i in [0,1]]
    def speed(q):return isqrt(int(q*U*10**24))
    lo,hi=[max(t) for t in zip(*pairs)]
    return [speed(lo),speed(hi)+1]
def discover(tag):
    a,b=0,5000
    assert fixed(tag,b)[1]<target and fixed(tag,a)[0]>target
    while a+1<b:
        u=(a+b)//2
        if fixed(tag,u)[1]<target:b=u
        else:a=u
    return b
def check(tag,ppm):
    assert ppm>0
    out=dict(tag=tag,sha256=hashlib.sha256(Path(tag+'.net').read_bytes()).hexdigest(),contact=contact(tag))
    for strict,p,name in ((True,0,'strict'),(False,0,'shifted'),(False,ppm,'wet')):
        got=fixed(tag,p,strict)
        section=Section(Path('.'),tag,p)
        section.strict=strict
        pair=section.both(False)
        assert pair[:2]==got
        out[name]=dict(nm_s=got,mpfr_nodes=1920,integer_nodes=pair[2],mm_s=(got[1]+999999)//1000000)
    assert out['wet']['nm_s'][1]<target
    assert fixed(tag,ppm-1)[0]>target
    assert days(0)>days(ppm)>0
    secs=(days(0)-days(ppm))*86400
    out.update(target_nm_s=target,excess_ppm=ppm,spare_ug=ppm*2028000,
        lower_microdays=int(days(ppm)*10**6),
        upper_microdays=1+int(days(0)*10**6),
        width_seconds_upper=int(secs)+1,
        gap_um_s=out['shifted']['mm_s']*1000-target//1000)
    assert out['sha256']==hashlib.sha256(Path(tag+'.net').read_bytes()).hexdigest()
    return out
if __name__=='__main__':
    tag=sys.argv[1]
    ppm=int(sys.argv[2]) if len(sys.argv)>2 else discover(tag)
    print(json.dumps(check(tag,ppm),sort_keys=True,indent=2))

