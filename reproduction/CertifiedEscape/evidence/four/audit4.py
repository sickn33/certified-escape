"""Cross-check values and derivatives by complex steps at high precision.
Separately prove the rounded terminal number by interval bisection in Arb.
The complex step is a diagnostic only.
"""
import json,random,subprocess,sys,math,itertools
from fractions import Fraction as Q
from pathlib import Path
from flint import acb,arb as A,ctx
from report import settings,target,const,MU,RSOI
if not __debug__:raise RuntimeError('Assertions required')
ctx.prec=220
def exact(q):
    return A(q.numerator)/q.denominator
def configure(tag):
    global w,b,c,T,L,M,S,E,K,D,H
    w=[A(float(x)) for x in Path(tag+'.net').read_text().split()]
    assert len(w)==69 and all(q.is_exact() for q in w)
    b=exact(Q('.001888')*RSOI**2/(2028*MU))
    c=A('41.0898635')*exact(RSOI/MU).sqrt()
    params=settings(target())
    T,L,M,S,E,K,D,H=[exact(params[k]) for k in ['T','L','M','S','E0','K','D','hh']]
def field(p,edge=False):
    a=[t-A(.5) for t in p]
    val=E+4*T*p[3]*(K+T*p[3])+(1+p[3])/250+w[68]
    grad=list(w[64:68])
    grad[3]+=4*T*K+8*T*T*p[3]+A(1)/250
    for i in range(4):val+=a[i]*w[64+i]
    for j in range(8):
        if w[56+j]==0:continue
        row=w[4*j:4*j+4]
        u=sum(v*q for v,q in zip(row,a))+w[32+j]
        v=u.tanh()*w[40+j]+w[48+j]
        val+=w[56+j]*v.tanh()
        t=w[56+j]*w[40+j]/((u.cosh()*v.cosh())**2)
        for k,r in enumerate(row):grad[k]+=t*r
    if edge:return val,grad[1]
    r,y,u,q=p
    vel=y*M;s=S*u
    rad=(1-2*(r*L+(1-q)*T*vel)).sqrt()
    speed=(val+2/rad).sqrt()
    vz=vel/rad
    trans=(speed*speed-vz*vz).sqrt()
    inv=1/(1+s/(20*(1-s)))
    d=grad[1]/M-(1-q)*T*grad[0]/L
    co=(-grad[3]/T-d*(val+1/rad))/speed
    norm=((2*vz-rad*d)**2+(2*trans)**2).sqrt()
    pw=co+(b*inv*norm+b*grad[2]*20*(1-s)**2/(c*S))/speed
    return [val,*grad,co,pw]
def derivatives(tag):
    configure(tag)
    g=random.Random(3109+target())
    points=[(a,b,u,q) for q in [0.,.125,.25,.5,.75,.875,1.] for a,b,u in itertools.product([0.,1.],repeat=3)]
    points+=[tuple(g.random() for j in range(4)) for i in range(200)]
    def chart(p):
        a,b,u,q=p
        return float(a*(1-q)**2*(1+float(D)*q)),float(b*q),float(u*(1-q)*(1+float(H)*q)),q
    points=list(map(chart,points))
    data=const()+str(len(points))+'\n'+'\n'.join(' '.join(map(str,row)) for row in points)+'\n'
    cmd=subprocess.run(['./audit4',tag+'.net'],input=data,text=True,capture_output=True,check=True)
    lines=cmd.stdout.splitlines();assert len(lines)==len(points)
    delta=A(2)**-72
    for i,(row,line) in enumerate(zip(points,lines)):
        doc=line.split()
        assert int(doc[0])==i and len(doc)==71
        z=list(map(float,doc[1:]));assert all(map(math.isfinite,z))
        f=field(list(map(A,row)));assert len(f)==7
        for k in range(4):
            q=[acb(A(v),delta if j==k else 0) for j,v in enumerate(row)]
            f.extend([v.imag/delta for v in field(q)])
        assert len(f)==35
        for k,v in enumerate(f):
            a,h=A(z[2*k]),A(z[2*k+1])
            eps=A(0) if k<7 else A('1e-36')
            assert a<=h and not v<a-eps and not v>h+eps,(tag,i,k,a,h,v)
    return len(points)*35
def terminal(tag,mm,shift=Q(0)):
    configure(tag)
    goal=exact(Q(mm**2,10**12)*RSOI/MU)
    low=exact(Q((mm-1)**2,10**12)*RSOI/MU)
    p=settings(target());assert exact(p['threshold'])<goal
    stack=[(A(0),A(1))];n=0;ok=False
    def val(y):
        v,gradient=field([A(0),y,A(0),A(1)],True)
        return v-exact(shift),gradient
    while stack:
        a,h=stack.pop();n+=1
        m=(a+h)/2;Qx=a.union(h)
        v,d=val(Qx);w,_=val(m)
        ok=ok or w>low
        if w>goal:raise ValueError(('too low',tag,mm,float(w)))
        if v<goal or w+d*(Qx-m)<goal:continue
        assert n<10000 and a<m<h
        stack.extend([(a,m),(m,h)])
    if not ok:
        # Valid upper may still be more than one mm/s above the actual maximum.
        ok=val(A(0))[0]>low or val(A(1))[0]>low
    return n,bool(ok)
if __name__=="__main__":
    for tag in sys.argv[1:]:
        data=json.load(open('results/'+tag+'.json'))
        assert data['trace'][0][0]==target()
        mm=data['trace'][0][1]
        print('AUDIT4',tag,derivatives(tag),mm,*terminal(tag,mm),flush=True)
