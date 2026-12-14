"""An upper speed on one mass slice excludes every larger terminal mass by rescaling."""
from integer_mass import R,U,Section,Path,json,hashlib,isqrt,sys
import subprocess
if not __debug__:raise RuntimeError('No optimized mode')
goal=1729775385000
def day_count(ppm):
    return R('41.0898635')*(1200-2028*R(ppm,10**6))/(R('.001888')*86400)
def fixed(tag,ppm):
    assert isinstance(ppm,int) and 0<=ppm<=10**5
    def get(mode):
        text=subprocess.check_output(['./fixed',tag+'.net',str(mode),str(ppm)],input=Path('grid.in').read_bytes())
        n,h,l=text.split()
        assert int(n)==960
        lo,hi=R(float(l)),R(float(h))
        assert 0<lo<=hi
        return lo,hi
    pairs=[get(i) for i in [0,1]]
    def speed(q):return isqrt(int(q*U*10**24))
    lo,hi=[max(t) for t in zip(*pairs)]
    return [speed(lo),speed(hi)+1]
def discover(tag):
    # Only find a trial. The actual decision uses one slice, with no monotonicity assumption.
    a,b=0,6250
    while b<100000 and fixed(tag,b)[1]>=goal:b*=2
    assert fixed(tag,b)[1]<goal and fixed(tag,a)[0]>goal
    while a+1<b:
        u=(a+b)//2
        if fixed(tag,u)[1]<goal:b=u
        else:a=u
    return b
def check(tag,ppm):
    assert ppm>0
    got=fixed(tag,ppm)
    assert got[1]<goal
    pair=Section(Path('.'),tag,ppm).both(False)
    assert pair[:2]==got
    assert day_count(ppm)>0 and day_count(0)>day_count(ppm)
    start=day_count(ppm)*10**6
    end=day_count(0)*10**6
    secs=(day_count(0)-day_count(ppm))*86400
    return dict(tag=tag,sha256=hashlib.sha256(Path(tag+'.net').read_bytes()).hexdigest(),
        target_nm_s=goal,excess_ppm=ppm,spare_ug=ppm*2028000,
        fixed_nm_s=got,mpfr_nodes=1920,integer_nodes=pair[2],
        lower_microdays=start.numerator//start.denominator,
        upper_microdays=1+end.numerator//end.denominator,
        width_seconds_upper=int(secs)+1)
if __name__=='__main__':
    tag=sys.argv[1]
    ppm=int(sys.argv[2]) if len(sys.argv)>2 else discover(tag)
    print(json.dumps(check(tag,ppm),sort_keys=True,indent=2))
