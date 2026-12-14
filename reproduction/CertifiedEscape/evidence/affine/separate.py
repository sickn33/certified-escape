"""Finite rational separation of affine residuals from a certified nonlinear bound."""
from grid import DIGEST, Q, MU, RSOI, lagrange, evaluate, math, json, hashlib, Path
from pathproof import check,hermite,P,NF,C0,B,C2
assert __debug__
d=json.loads(Path("best.json").read_text())
assert hashlib.sha256(Path('best.json').read_bytes()).hexdigest()==DIGEST
X,Z=[list(map(Q,d[k])) for k in ('x','z')]
U,H=[[list(map(Q,row)) for row in d[k]] for k in ('U','H')]
span=Q(d['span'])
assert Q('.1')<=span<Q('.100001')
CL=Q('62.58262');CH=Q('62.582621')
assert CL**2<C2<CH**2 and C0==CL
# The four parameters are a value u at the exit reference point,
# a radial slope a, an angular slope d and a mass slope g.
ref=Q('.9374205')
def target(speed):
    return Q(speed)**2*RSOI/(MU*10**6)

scale=10**14
def down(v):return Q(math.floor(v*scale),scale)
def up(v):return -down(-v)
def roots(v):
    assert v>0
    a=math.isqrt(int(scale*scale*v))
    return Q(a,scale),Q(a+1,scale)
def grid(x,z):
    i=next(i for i in range(18) if X[i]<=x<=X[i+1])
    j=next(j for j in range(20) if Z[j]<=z<=Z[j+1])
    a=(x-X[i])/(X[i+1]-X[i]);t=(z-Z[j])/(Z[j+1]-Z[j])
    r,h=[evaluate(m,i,j,a,t) for m in (U,H)]
    return r,(h-r)/span
def cell(i,j,l,k,tail):
    dx=X[i+1]-X[i];dz=Z[j+1]-Z[j]
    x=X[i]+l*dx;z=Z[j]+k*dz
    W=H if tail else U
    def der(v):return [4*v-3,4-8*v,4*v-1]
    def tensor(p,q):return sum(u*v*W[2*i+s][2*j+r] for s,u in enumerate(p) for r,v in enumerate(q))
    wx=tensor(der(l),lagrange(k))/dx
    wz=tensor(lagrange(l),der(k))/dz
    w=evaluate(W,i,j,l,k)
    wn=0 if tail else (evaluate(H,i,j,l,k)-w)/span
    n=1+span if tail else Q(1)
    s=(n-1)/(n-1+Q('.05'))
    return x,z,w+2/x,wx,wz,wn,s,B/n,20*(1-s)**2
D0=cell(5,10,0,0,False)
P1=cell(8,7,1,1,False)
P2=cell(8,6,0,0,True)
P3=cell(11,19,0,1,True)
def witness(data,k=1703):
    check(data)
    # A second polynomial inequality bounds the normalized mass from below.
    T=Q(data['duration']);dt=T/4096;eta=Q('.99999')
    knots=[list(map(Q,row)) for row in data['knots']]
    for i in range(k,4096):
        x,p,f,w,g=hermite(knots[i],knots[i+1],dt)
        m=P([NF+B*(T-i*dt)/CL,-B*dt/CL])
        x2=x*x; ar=x2*f-x*w*w+1;at=x2*g+x*w*p
        assert (m*m*(ar*ar+at*at)-x2*x2*((eta*B)**2)).lower()>0
    t=B*(T-k*dt)/(CL*NF)
    assert 0<t<span
    v=eta*CL/CH*(t-t*t/2)
    lo=v+v*v/2
    assert 0<lo<t
    # m-1 lies in [lo,t] after division by NF.
    x,p,_,w,_=knots[k]
    E=p*p+w*w-2/x
    zl,zh=roots(p*p/(p*p+w*w))
    assert p<0
    zL,zH=-zh,-zl
    # Enclose the quadratic interpolation in z with its three ordinates
    # on the very small interval [zL,zH]. This checks grid-cell membership.
    assert any(Z[i]<=zL<=zH<=Z[i+1] for i in range(20))
    def eval_m(s):
        W,V=grid(x,s)
        return [W+V*lo,W+V*t]
    left=eval_m(zL);right=eval_m(zH);mid=eval_m((zL+zH)/2)
    upper=max(max(left),max(right),max(2*m-(l+r)/2 for m,l,r in zip(mid,left,right)))
    sl=lo/(lo+Q('.05'));sh=t/(t+Q('.05'))
    assert Q('.302')<sl<sh<Q('.304')
    assert upper-E<Q('.042')
    return x,zL,zH,sl,sh,up(upper-E)
RAW=[cell(11,2,0,0,False),cell(11,2,0,0,True),cell(4,11,0,1,True),cell(17,8,(1-X[17])/(X[18]-X[17]),1,False)]
GUARD=[P1,P2,P3]
def inward_gate(source):
    A=json.loads(Path(source).read_text())
    assert A['deg']==[6,3,3] and len(A['w'])==112 and all(type(v)==int for v in A['w'])
    L=Q('1.000003')
    for k,(x,z,Y,wx,wz,wn,s,T,sn) in enumerate((P1,P2)):
        assert s==k*span/(k*span+Q('.05')) and T==B/(1+k*span)
        lo,hi=roots(1-x/L); y=x/L
        l=lo*5/4;h=hi*5/4
        assert 0<l<h<1
        # Enclose angular Bernstein coefficients at the tested radial coordinate.
        bounds=[]
        for j in range(4):
            a,c=Q(0),Q(0)
            for i in range(7):
                w=Q(A['w'][16*i+4*j+3*k]*math.comb(6,i),10**12)
                r=w*l**i*(1-h)**(6-i);t=w*h**i*(1-l)**(6-i)
                a+=min(r,t);c+=max(r,t)
            bounds.append((a,c))
        dq=min(Q(60,13)*(bounds[j+1][0]-bounds[j][1]) for j in range(3))
        assert y+min(lo*dq,hi*dq)>0
        # The clipped endpoint is worst. This test precedes coefficient search.
        Amax=bounds[3][1]
        hmin=T+Q('.0005001')+(y*Q('.35')-max(lo*Amax,hi*Amax))/x**2
        assert 2*(L-x)*hmin>2
for table in ('k3.json','sharper.json'):inward_gate(table)
def start(data,flight,speed):
    goal=target(speed)
    x,p,_,w,_=map(Q,data['knots'][-1])
    assert x==1 and p>0
    z0,z1=roots(p*p/(p*p+w*w))
    assert ref<=z0<=z1<ref+Q(1,10**7)
    um=up(goal-grid(1,ref)[0])
    assert um<0
    assert grid(1,-1)[0]+2+um-Q('.053')*(1+ref)<0
    E=p*p+w*w-2
    assert any(Z[i]<z0<z1<Z[i+1] for i in range(20))
    l,m,r=[grid(1,t)[0] for t in (z0,(z0+z1)/2,z1)]
    assert E-max(l,r,2*m-(l+r)/2)-Q('.053')*(z1-ref)>Q('-.046')
    z=Q('.532')
    assert grid(1,z)[0]-Q('.046')-Q('.123')*(z-ref)>goal
    w,wn=grid(1,-1)
    assert w+span*wn+2+um+Q('.123')*(1+ref)-Q('.4')<0
    x,z,Y,wx,wz,wn,s,b,sn=P3
    assert z==1 and wn==0 and Y-Q('.046')-(z-ref)*Q('.123')-s*Q('.4')>7
    # For contradiction assume a<=-.018, so (x-1)*a is nonnegative.
    assert -wx+Q('.018')+2*b-B*sn*Q('.4')/(CL*roots(Q(7))[0])>0
    x,z,Y,wx,wz,wn,s,b,sn=D0
    assert z==0 and s==0 and wz>Q('.123') and wn+sn>0
    hi=Y+um+Q('.018')*(1-x)+ref*Q('.123')
    assert 1/x-1/(x*x*hi)>0
    assert -(wz+Q('.053'))*(1/x-1/(x*x*hi))+2*b+B*(wn+sn)/(CH*roots(hi)[1])>0
    x,zl,zh,sl,sh,gap=flight
    assert gap+um+(1-x)*Q('-2')+(ref-zl)*Q('.123')+sh<0
    return [(Q('-.046'),um),(Q('-.018'),Q(2)),(Q('-.123'),Q('.053')),(Q('-.4'),Q(1))]
def Cprod(a,b,lo,hi):
    return min(a*lo,a*hi,b*lo,b*hi),max(a*lo,a*hi,b*lo,b*hi)
def line(p,box,guard):
    (u,a,d,g)=[low for low,_ in box]
    x,z,Y,wx,wz,wn,s,T,sn=p
    H=[Q(1),x-1,z-ref,s]
    y=Y+sum(v*l for v,(l,h) in zip(H,box))
    yl=down(Y+sum(min(v*l,v*h) for v,(l,h) in zip(H,box)))
    yh=up(Y+sum(max(v*l,v*h) for v,(l,h) in zip(H,box)))
    if guard and z<0:assert yh*z*z<min(Q('3.6')*(1-x),Q(2))
    assert Q(1)<yl<=y<=yh
    yl0=roots(yl)[0];yh0=roots(yh)[1]
    ql=wz+d;qh=wz+box[2][1]
    assert 0<ql<=qh
    mu=wn+sn*g;mh=wn+sn*box[3][1]
    j=1-z*z
    # Lower endpoint of the powered HJB rate at the lower coefficient corner.
    r=-z*(wx+a)-j*ql*(1/x-1/(x*x*y))+T*roots(4+j*ql**2/y**2)[0]
    r+=B*mu/(CL*roots(y)[0] if mu<0 else CH*roots(y)[1])
    # Lower and upper bounds on partial derivative with respect to Y,
    # taking angular and mass slopes as independent arguments.
    nh=roots(4+j*qh**2/yl**2)[1]
    nl=roots(4+j*ql**2/yh**2)[0]
    cl,cu=Cprod(-mh,-mu,B/(2*CH*yh*yh0),B/(2*CL*yl*yl0))
    bl=-j*qh/(x**2*yl**2)-T*j*qh**2/(yl**3*nl)+cl
    bh=-j*ql/(x**2*yh**2)-T*j*ql**2/(yh**3*nh)+cu
    # Chain rule and one-sided lower partials.
    slope=[min(k*bl,k*bh) for k in H]
    slope[1]-=z
    slope[2]+=-j*(1/x-1/(x*x*yh))+T*j*ql/(yh**2*nh)
    slope[3]+=B*sn/(CH*yh0)
    # Each parameter displacement from the corner is nonnegative.
    return down(r),[down(k) for k in slope]
def position(flight,box):
    x,zl,zh,sl,sh,gap=flight
    slope=[Q(-1),1-x,ref-zh,-sl]
    c=-gap-max(map(abs,box[2]))*(zh-zl)-max(map(abs,box[3]))*(sh-sl)
    return down(c+sum(g*v[0] for g,v in zip(slope,box))),list(map(down,slope))
def dual(rows):
    # Seek nonnegative multipliers cancelling the 4 slopes. The fifth
    # constraint is the upper endpoint of u in the current box.
    A=[[row[1][k] for row in rows]+[Q(-int(k==0))] for k in range(4)]
    for i in range(4):
        for k in range(i,4):
            if A[k][i]:break
        else:return None
        A[i],A[k]=A[k],A[i]
        A[i]=[a/A[i][i] for a in A[i]]
        for k in range(4):
            if k!=i:A[k]=[v-A[k][i]*u for u,v in zip(A[i],A[k])]
    result=[row[-1] for row in A]
    if min(result)<0:return None
    return result
def reduce_box(box,flight,history,guard):
    for it in range(36):
        history[0]+=1
        rows=([line(p,box,True) for p in GUARD]+[position(flight,box)] if guard else [line(p,box,False) for p in RAW])
        m=dual(rows)
        if m is not None:
            v=sum(a*r[0] for a,r in zip(m,rows))-(box[0][1]-box[0][0])
            if v>0:
                history[1]+=1;history[3]=min(history[3],v)
                return None
        out=list(box)
        # Intersect the coordinate projections of each necessary halfspace.
        for r,G in rows:
            m=[min(Q(0),g*(h-l)) for g,(l,h) in zip(G,box)]
            top=-r-sum(m)
            if top<0:
                history[2]+=1
                return None
            for k,g in enumerate(G):
                if not g:continue
                l,h=out[k]
                v=box[k][0]+(top+m[k])/g
                if g>0:h=min(h,up(v))
                if g<0:l=max(l,down(v))
                if h<l:
                    history[2]+=1
                    return None
                out[k]=l,h
        if box==out:break
        box=out
    return box
def exclude(box,flight,speed,guard):
    stack=[(box,0)]
    hist=[0,0,0,1]
    nodes=0;deep=0
    while stack:
        box,depth=stack.pop()
        nodes+=1; deep=max(deep,depth)
        nextbox=reduce_box(box,flight,hist,guard)
        if nextbox is None:continue
        if depth>=27 or nodes>10000:raise RuntimeError(('uncertain',nodes,box))
        k=max(range(4),key=lambda j:(nextbox[j][1]-nextbox[j][0])*[1,2,2,1][j])
        lo,hi=nextbox[k]
        mid=(lo+hi)/2
        for part in [(lo,mid),(mid,hi)]:stack.append((nextbox[:k]+[part]+nextbox[k+1:],depth+1))
    print("AFFINE_EXCLUDED","guard" if guard else "plain","threshold_m_s",speed,"nodes",nodes,"depth",deep,"cuts",hist[:3],"smallest_dual_lower_bound",float(hist[3]) if hist[1] else None,flush=True)
if __name__=='__main__':
    data=json.loads(Path('improved.json').read_text())
    path=witness(data)
    print(list(map(float,path)),flush=True)
    for speed,guard in [('1732.350',True),('1735.400',False)]:
        exclude(start(data,path,speed),path,speed,guard)
