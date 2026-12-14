"""Exact comparison with spatially varying corrections on the terminal slice."""
from grid import *
raw=Path('best.json').read_bytes()
assert hashlib.sha256(raw).hexdigest()==DIGEST
d=json.loads(raw)
X,Z=[list(map(Q,d[k])) for k in ('x','z')]
U,H=[[list(map(Q,row)) for row in d[k]] for k in ('U','H')]
def der(v):return [4*v-3,4-8*v,4*v-1]
def tensor(p,q):return sum(u*v*U[2*i+k][2*j+l] for k,u in enumerate(p) for l,v in enumerate(q))
B=Q('.001888')*RSOI**2/(2028*MU)
c=Q('62.58262')
assert c**2*MU/RSOI<Q('41.0898635')**2
def lower_sqrt(v):return Q(math.isqrt(int(v*10**48)),10**24)
j=next(k for k in range(20) if Z[k]<=Q('.9374204')<Z[k+1])
e=evaluate(U,17,j,(1-X[17])/(X[18]-X[17]),(Q('.9374204')-Z[j])/(Z[j+1]-Z[j]))
i,j=17,7
dx,dz=X[i+1]-X[i],Z[j+1]-Z[j]
a,t=(1-X[i])/dx,Q(37,64)
x,z=Q(1),Z[j]+t*dz
assert 0<a<1 and 0<t<1
wx,wz=tensor(der(a),lagrange(t))/dx,tensor(lagrange(a),der(t))/dz
w=evaluate(U,i,j,a,t)
wn=(evaluate(H,i,j,a,t)-w)/Q(d['span'])
Y=w+2/x
S=1-z*z
h=Q(1,100000)
v=-Q(1,20000)
n=Q(1)
assert wn<0 and wz>0
def diff_tensor(p,q):return sum(u*v*(H[2*i+k][2*j+l]-U[2*i+k][2*j+l]) for k,u in enumerate(p) for l,v in enumerate(q))/Q(d['span'])
sx=diff_tensor(der(a),lagrange(t))/dx
sz=diff_tensor(lagrange(a),der(t))/dz
eps=Q('.005')
v=start=Q('-.001')
for k in range(9999):
    Xlo=min(wx+sx*(n-1),wx+sx*(n-1+h))
    Zlo=min(wz+sz*(n-1),wz+sz*(n-1+h))
    Xlo-=eps;Zlo-=eps
    assert z<0 and Zlo>0
    ymax=Y+wn*(n-1)+v
    assert ymax<1
    drift=-z*Xlo-Zlo*S*(1/x-1/(x*x*ymax))
    force=lower_sqrt(4+S*(Zlo/ymax)**2)/(n+h)
    rhs=drift+B*force
    slope=Q(math.ceil((-rhs*c*lower_sqrt(ymax)/B-wn)*950),1000)+Q(1,1000)
    ymin=ymax+h*(wn+slope)
    assert slope<0 and 0<ymin<=ymax
    assert rhs+B*(wn+slope)/(c*lower_sqrt(ymin))>0,(k,float(slope))
    n+=h;v+=h*slope
    h0=(evaluate(U,17,0,a,0)+2)+(evaluate(H,17,0,a,0)-evaluate(U,17,0,a,0))*(n-1)/Q(d['span'])
    if h0+v+eps*(1+z)<=0:break
assert h0+v+eps*(1+z)<=0 and n<1+Q(d['span'])
print(k+1,float(n),float(v),float(h0),math.isqrt(int((e+start-eps*(Q('.9374204')-z))*MU/RSOI*10**18)))
assert k+1==567 and v==Q('-.10329353') and h0<Q('.099470')
assert -1<z<Q('.9374204')
assert (e+start-eps*(Q('.9374204')-z))*MU/RSOI*10**6>Q('1734.53862')**2
