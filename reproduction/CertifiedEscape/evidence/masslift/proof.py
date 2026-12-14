"""Constant excess mass. Establish the two supplemental obligations and cross-check both sections."""
from integer_tent import R,U,Section,Path,json,hashlib,isqrt,sys
import subprocess,os,re
if not __debug__: raise RuntimeError('Assertions required')
target=1729775385000
def days(ppm):
    return R('41.0898635')*(1200-2028*R(ppm,10**6))/(R('.001888')*86400)
def call(*args):
    return subprocess.check_output(args,input=Path('grid.in').read_bytes()).split()
def contact(tag,k):
    status,sigma,n,t,live,out,low,rate=call('./shift_tent',tag+'.net',str(k))
    assert status==b'SHIFT_TENT' and int(sigma)==k and int(n)==360
    assert int(t)+int(n)==2*(int(live)+int(out)) and min(int(live),int(out))>0
    assert 0<R(float(low)) and R(float(rate))<0
    return dict(roots=int(n),nodes=int(t),tested_leaves=int(live),outside=int(out),lower_y=float(low),rate_max=float(rate))
def fixed(tag,ppm):
    assert isinstance(ppm,int) and 0<=ppm<=5000
    def get(mode):
        n,h,l=call('./section',tag+'.net',str(mode),str(ppm),'1')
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
def identities(k):
    assert type(k)==int and 0<k<=250
    R0=R('6578.137')*R('140.56362666731277')
    b=R('.001888')*R0**2/(2028*R('398600.44'))
    assert 2*b*R(k,10**6)<R('0.001')
    # S <= sqrt(1+2 t Fc Bc^2/(L^2 Ac)) < 1+0.84 t by concavity on the first strip.
    for t in [R(0),R(16,25)]:
        assert (R('.84')+R('.3528')*t)*(1-t*t)>R('1.057')**2/R('1.8')
    assert R(625,369)*(1-R(16,25)**2)==1
    assert R('.08')<R('1.8')
def tally(s,lines,k):
    assert s[0]=='LIFT' and s[1:3]==['0','18'] and s[4:6]==['0',str(k)] and len(s)==8
    nodes,reused,dominated=map(int,[s[3],s[6],s[7]])
    rows=[list(map(int,r.split())) for r in lines]
    assert len(rows)==360
    for t,(i,j,c,e) in enumerate(rows):
        assert (i,j)==divmod(t,20) and c>=2 and c%2==0 and e==0
    assert nodes==sum(r[2] for r in rows) and 0<reused+dominated<=(nodes+720)//2
    assert min(reused,dominated)>=0
    return dict(roots=720,nodes=nodes,leaves=(nodes+720)//2,reused=reused,from_comparison=dominated)
def trace(tag,k,rerun=True):
    base=Path('results')
    saved=(base/(tag+'.'+str(k))).read_text()
    rows=(base/(tag+'.cells')).read_text()
    if rerun:
        p=subprocess.run(['./lift','0','18',tag+'.net',str(k)],input=Path('grid.in').read_text(),capture_output=True,env={**os.environ,'TRACE':'1','COUNTCAP':''},text=True,check=True)
        assert p.stdout==saved
        assert p.stderr.split('DOMINATED')[0]==rows
    return tally(saved.split(),rows.splitlines(),k)
def check(tag,k,ppm,rerun=True):
    identities(k)
    assert re.fullmatch('c[0-9][0-9]',tag) and ppm>k
    out=dict(tag=tag,sha256=hashlib.sha256(Path(tag+'.net').read_bytes()).hexdigest(),offset_ppm=k,
             contact=contact(tag,k),transport=trace(tag,k,rerun))
    for p,name in ((k,'exit'),(ppm,'wet')):
        got=fixed(tag,p)
        section=Section(Path('.'),tag,p)
        section.strict=True
        pair=section.both(False)
        assert pair[:2]==got
        out[name]=dict(nm_s=got,mpfr_nodes=1920,integer_nodes=pair[2],mm_s=(got[1]+999999)//1000000)
    assert out['wet']['nm_s'][1]<target and fixed(tag,ppm-1)[0]>target
    physical=ppm-k
    assert days(0)>days(physical)>0
    secs=(days(0)-days(physical))*86400
    out.update(target_nm_s=target,excess_ppm=physical,spare_ug=physical*2028000,
        lower_microdays=int(days(physical)*10**6),upper_microdays=1+int(days(0)*10**6),
        width_seconds_upper=int(secs)+1,gap_um_s=out['exit']['mm_s']*1000-target//1000)
    assert out['sha256']==hashlib.sha256(Path(tag+'.net').read_bytes()).hexdigest()
    return out
if __name__=='__main__':
    tag=sys.argv[1]
    k=int(sys.argv[2])
    ppm=int(sys.argv[3])+k if len(sys.argv)>3 else discover(tag)
    print(json.dumps(check(tag,k,ppm),sort_keys=True,indent=2))
