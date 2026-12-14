"""Independent arithmetic regression for the optional alternate C22 sweep."""
from fractions import Fraction as Q
import struct,math,random,subprocess
from flint import arb as A,ctx
if not __debug__:raise RuntimeError('Assertions required')
def evaluate(lines):
    def bits(v):return str(struct.unpack('>Q',struct.pack('>d',float(v)))[0])
    lines=[line[0]+' '+' '.join(map(bits,line[2:].split())) for line in lines]
    request='\n'.join(lines)+'\n'
    p=subprocess.run(['./test'],input=request,capture_output=True,check=True,text=True)
    data=p.stdout.splitlines()
    assert len(data)==len(lines)
    for line in data:
        nums=[float.fromhex(v) for v in line.split()]
        assert len(nums)%2==0 and all(math.isfinite(v) for v in nums)
        yield list(zip(nums[::2],nums[1::2]))
def verify():
    ctx.prec=200
    rng=random.Random(31922)
    intervals=[]
    basics=[(-1.,1.),(-5.,-2.),(0.,0.),(0.,.5),(.1,1.),(1.,1.),(-1.,0.)]
    intervals.extend((x,y,z,t) for x,y in basics for z,t in basics)
    for i in range(4000):
        def draw():return math.ldexp(rng.uniform(-1,1),rng.randint(-340,340))
        x,y=sorted((draw(),draw()))
        z,t=sorted((draw(),draw()))
        intervals.append((x,y,z,t))
    commands=['a '+' '.join(map(repr,row)) for row in intervals]
    for row,iv in zip(intervals,evaluate(commands)):
        x,y,z,t=map(Q,row)
        corners=[a*b for a in (x,y) for b in (z,t)]
        tests=[(x+z,y+t),(x-t,y-z),(min(corners),max(corners)),
               (0 if x<=0<=y else min(x*x,y*y),max(x*x,y*y))]
        if z>0:
            corners=[a/b for a in (x,y) for b in (z,t)]
            tests.append((min(corners),max(corners)))
        assert len(tests)==len(iv)
        assert all(Q(l)<=a<=b<=Q(h) for (a,b),(l,h) in zip(tests,iv))
    extreme=math.nextafter(math.inf,0.)
    roots=[0.,extreme]+[math.ldexp(1.,i) for i in range(-1074,1024)]
    roots.extend(math.ldexp(rng.uniform(.5,1.),rng.randrange(-1072,1025)) for _ in range(2000))
    for f,((l,h),) in zip(roots,evaluate(['r '+repr(f) for f in roots])):
        assert l>=0 and Q(l)**2<=Q(f)<=Q(h)**2
    pts=set(f for j in range(10241) for f in (j/512.,math.nextafter(j/512.,math.inf),math.nextafter(j/512.,-math.inf)))
    pts.update([-32.,21.,-20.,0.,1e-305,1e-185,-1e-220])
    pts.update(rng.uniform(-21.,21.) for _ in range(6000))
    pts.update(-j/512. for j in range(1,10241))
    pts=sorted(pts)
    for f,((l,h),) in zip(pts,evaluate(['t '+repr(f) for f in pts])):
        v=A(f).tanh()
        assert -1<=l<=h<=1 and A(l)<=v and v<=A(h),(f,l,h,v)
    for flag in 'rdom':
        p=subprocess.run(['./test',flag],capture_output=True)
        assert p.returncode==(9 if flag!='m' else 2)
    print('ALTERNATE_PRIMITIVES',len(intervals),len(roots),len(pts),4,flush=True)
if __name__=='__main__':verify()
