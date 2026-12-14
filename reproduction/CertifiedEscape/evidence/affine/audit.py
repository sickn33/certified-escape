"""Cross-check the separation claim with ball arithmetic, independent interpolants
and interval automatic differentiation. Run with assertions, python-flint 0.9.0.
"""
import json, hashlib, sys, math
from pathlib import Path
from fractions import Fraction as F
from flint import arb as A, ctx, arb_mat
from bernstein import B
if not __debug__: raise RuntimeError("Enable assertions")
ctx.prec=168
def ball(q): return A(q.numerator)/q.denominator
def out(v,upper):
    a=math.nextafter(float(v.upper() if upper else v.lower()),math.inf if upper else -math.inf)
    assert (A(a)>v if upper else A(a)<v)
    return a
assert hashlib.sha256(Path('best.json').read_bytes()).hexdigest()=='3ee48af8a2be0b887d118162129c6c21f06d72299cb1989dcdcfd2d15eb24aa9'
data=json.load(open('best.json'))
def ieee(x):
    a=A(x)
    assert a.is_exact() and a==ball(F.from_float(x))
    return a
X,Z=[[ieee(x) for x in data[k]] for k in ('x','z')]
G,H=[[[ieee(x) for x in r] for r in data[k]] for k in ('U','H')]
step=ieee(data["span"])
R=F('6578.137')*F('140.56362666731277')
mu=F('398600.44')
bq=F('0.001888')*R**2/(2028*mu)
b=ball(bq); c=A('41.0898635')*ball(R/mu).sqrt()
ref=A('0.9374205')
def quad(v,t):
    l,m,r=v
    a=2*(r-2*m+l);d=4*m-r-3*l
    return (a*t+d)*t+l,2*a*t+d
def sample(x,z,i,j,high):
    dx=X[i+1]-X[i];dz=Z[j+1]-Z[j]
    h=(x-X[i])/dx;r=(z-Z[j])/dz
    v=H if high else G
    part=[quad(v[2*i+k][2*j:2*j+3],r) for k in range(3)]
    y,dy=quad([row[0] for row in part],h)
    slope=quad([row[1] for row in part],h)[0]
    return y,dy/dx,slope/dz
def location(table,x):
    return next(i for i in range(len(table)-1) if table[i]<=x<=table[i+1])
def field(x,z,high=False):
    return sample(x,z,location(X,x),location(Z,z),high)[0]
def point(i,j,x,z,high):
    w,a,d=sample(x,z,i,j,high)
    g=A(0) if high else (sample(x,z,i,j,True)[0]-w)/step
    n=A(1)+step if high else A(1)
    s=1-1/(1+20*(n-1))
    return x,z,w+2/x,a,d,g,s,n
front=point(11,19,X[11],A(1),True)
equator=point(5,10,X[5],A(0),False)
plain=[point(11,2,X[11],Z[2],t) for t in (False,True)]+[point(4,11,X[4],Z[12],True),point(17,8,A(1),Z[9],False)]
guarded=[point(8,7,X[9],Z[8],False),point(8,6,X[8],Z[6],True),front]
def witness():
    d=json.load(open('improved.json'))
    rows=[list(map(F,r)) for r in d['knots']];N=len(rows)-1
    assert N==4096
    end=F(d['duration']);dt=end/N
    k=1703;NF=F('1.0000001');c0=F('62.58262');eta=F('0.99999')
    assert c>ball(c0)
    for i,(l,r) in enumerate(zip(rows,rows[1:])):
        x,p,a,w,g=l;X1,P1,A1,W1,G1=r
        s=B([x,x+dt*p/5,x+2*dt*p/5+dt**2*a/20,X1-2*dt*P1/5+dt**2*A1/20,X1-dt*P1/5,X1])
        v=B([w,w+dt*g/3,W1-dt*G1/3,W1])
        mass=B([NF+bq*(end-dt*j)/c0 for j in (i,i+1)])
        ar=s*s*s.diff().diff()*(1/dt**2)-s*v*v+1
        at=s*(s*v).diff()*(1/dt)
        force=mass*mass*(ar*ar+at*at)
        limit=s*s*s*s*(bq*bq)
        assert (limit-force).pos() and v.pos() and (s-F('6378.137')/R).pos()
        assert (s.diff().pos() if i==N-1 else (B([1])-s).pos())
        if i>=k:assert (force-limit*(eta**2)).pos()
    # Scaled mass from the integrated bound; use rigorous log/exp here.
    t=ball(bq*dt*(N-k)/(c0*NF))
    low=((ball(eta*c0)/c)*(1+t).log()).exp()-1
    dm=low.union(t)
    assert dm>0 and dm<step
    x,p,_,w,_=map(ball,rows[k]);z=p/(p*p+w*w).sqrt()
    assert z<0
    E=p*p+w*w-2/x
    dry=field(x,z);s=dm/(A('0.05')+dm)
    gap=dry+(field(x,z,True)-dry)*dm/step-E
    xf,pf,_,wf,_=map(ball,rows[-1]);zf=pf/(pf*pf+wf*wf).sqrt()
    assert xf==1 and pf>0 and zf>ref
    return (x,z,s,gap),(zf,pf*pf+wf*wf-2)
def first(speed,visit,final):
    zf,ef=final;goal=A(speed)**2*ball(R/(10**6*mu))
    u=goal-field(A(1),ref)
    assert u<0 and field(A(1),A(-1))+2+u<A('.053')*(1+ref)
    assert ef-field(A(1),zf)-A('.053')*(zf-ref)>A('-.046')
    assert field(A(1),A('.532'))-A('.046')+A('.123')*(ref-A('.532'))>goal
    assert field(A(1),A(-1),True)+2+u+A('.123')*(1+ref)<A('.4')
    x,z,y,wx,wz,wn,s,n=front
    assert z==1 and wn==0 and y-A('.046')-A('.123')*(1-ref)-A('.4')*s>7
    assert 2*b/n-wx+A('.018')-8*(1-s)**2*b/(c*A(7).sqrt())>0
    x,z,y,wx,wz,wn,s,n=equator
    assert z==0 and s==0 and wz>A('.123') and wn+20>0
    top=y+u+(1-x)*A('.018')+A('.123')*ref
    assert x*top>1
    assert (1-x*top)*(wz+A('.053'))/(x*x*top)+2*b/n+b*(20+wn)/(c*top.sqrt())>0
    x,z,s,gap=visit
    assert gap+u-2*(1-x)+A('.123')*(ref-z)+s<0
    return [(out(A('-.046'),False),out(u,True)),(out(A('-.018'),False),2.),(out(A('-.123'),False),out(A('.053'),True)),(out(A('-.4'),False),1.)]
class Jet:
    def __init__(self,v,g=None):
        self.v=v
        self.g=[A(0)]*4 if g is None else g
    def __neg__(self):return Jet(-self.v,[-x for x in self.g])
    def __add__(self,y):
        if not isinstance(y,Jet):return Jet(self.v+y,self.g)
        return Jet(self.v+y.v,[a+t for a,t in zip(self.g,y.g)])
    __radd__=__add__
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return -self+y
    def __mul__(self,y):
        if not isinstance(y,Jet):return Jet(self.v*y,[x*y for x in self.g])
        return Jet(self.v*y.v,[x*y.v+t*self.v for x,t in zip(self.g,y.g)])
    __rmul__=__mul__
    def __truediv__(self,y):
        if not isinstance(y,Jet):return self*(1/y)
        v=self.v/y.v
        return Jet(v,[(a-v*t)/y.v for a,t in zip(self.g,y.g)])
    def __rtruediv__(self,y):return Jet(y)/self
    def sqrt(self):
        v=self.v.sqrt()
        return Jet(v,[x/(2*v) for x in self.g])
def guard_balls(source):
    coeff=json.loads(Path(source).read_text())['w']
    L=A('1.000003')
    for k,(x,z,y,wx,wz,wn,s,n) in enumerate(guarded[:2]):
        u=(1-x/L).sqrt();v=u*5/4
        weights=[]
        for j in range(4):
            row=[A(coeff[16*i+4*j+3*k])/10**12 for i in range(7)]
            for m in range(6):
                row=[a*(1-v)+v*t for a,t in zip(row,row[1:])]
            weights.append(row[0])
        assert all(x/L+u*(w2-w1)*60/13>0 for w1,w2 in zip(weights,weights[1:]))
        assert 2*(L-x)*(b/n+A('.0005001')+(A('.35')*x/L-u*weights[-1])/x**2)>2
for table in ('k3.json','sharper.json'):guard_balls(table)
def constraints(param,visit,guard):
    u,a,d,g=[Jet(v,[A(int(i==j)) for j in range(4)]) for i,v in enumerate(param)]
    result=[]
    for x,z,y,wx,wz,wn,s,n in (guarded if guard else plain):
        Y=u+a*(x-1)+d*(z-ref)+g*s+y
        assert Y.v>0
        if guard and z<0:assert z*z*Y.v<A('3.6')*(1-x) and z*z*Y.v<2
        fac=(1-z*z)
        delta=(d+wz)/Y
        drift=-(a+wx)*z-((d+wz)-delta/x)*(fac/x)
        interaction=(delta*delta*fac+4).sqrt()*(b/n)
        rate=drift+interaction+(g*(20*(1-s)**2)+wn)*(b/c)/Y.sqrt()
        result.append(rate)
    if guard:
        x,z,s,gap=visit
        result.append(-u+a*(1-x)+d*(ref-z)-g*s-gap)
    return result
def contract(box,visit,guard):
    for it in range(20):
        hull=[A(l).union(A(h)) for l,h in box]
        mid=[(A(l)+A(h))/2 for l,h in box]
        width=[x-m for x,m in zip(hull,mid)]
        f=[j.v for j in constraints(mid,visit,guard)]
        grad=[j.g for j in constraints(hull,visit,guard)]
        # A nonnegative weighted sum, with all weights rounded to exact
        # dyadics, including the upper endpoint constraint on u.
        try:
            mat=arb_mat([[row[j].mid() for row in grad] for j in range(4)])
            joint=mat.solve(arb_mat([[-1],[0],[0],[0]]))
            mul=[joint[k,0].mid() for k in range(4)]
        except (ValueError,ZeroDivisionError):mul=[]
        if mul and min(mul)>=0:
            e=mid[0]-A(box[0][1])+sum(x*y for x,y in zip(mul,f))
            for j in range(4):
                e+=width[j]*(int(j==0)+sum(x*g[j] for x,g in zip(mul,grad)))
            if e>0:return None
        new=list(box)
        for v,g in zip(f,grad):
            terms=[t*x for t,x in zip(g,width)]
            if v+sum(terms)>0:return None
            for i,t in enumerate(g):
                if not (t>0 or t<0):continue
                side=mid[i]-(v+sum(terms[:i]+terms[i+1:]))/t
                l,h=new[i]
                if t>0 and side<A(h):h=min(h,out(side,True))
                if t<0 and side>A(l):l=max(l,out(side,False))
                if h<l:return None
                new[i]=l,h
        if new==box:return new
        box=new
    return box
def exclude(box,visit,guard):
    count=0;deep=0
    stack=[(box,0)]
    while stack:
        box,k=stack.pop();count+=1;deep=max(deep,k)
        outbox=contract(box,visit,guard)
        if outbox is None:continue
        assert k<52 and count<10000,(k,count,outbox)
        j=max(range(4),key=lambda j:outbox[j][1]-outbox[j][0])
        l,h=outbox[j];cut=(l+h)/2
        assert l<cut<h
        for t in [(l,cut),(cut,h)]:
            stack.append((outbox[:j]+[t]+outbox[j+1:],k+1))
    print("ARB_EXCLUDED", "guard" if guard else "plain",count,deep,flush=True)
if __name__=="__main__":
    visit,final=witness()
    print('flight',*visit,flush=True)
    for speed,guard in [('1732.350',True),('1735.400',False)]:
        print(speed,flush=True)
        exclude(first(speed,visit,final),visit,guard)
