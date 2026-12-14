"""Exact tensor Bernstein verification of a continuum of full-burn flights.
Time is the fast Kronecker index. The second variable is the excess parameter.
"""
from fractions import Fraction as F
from math import comb,lcm,gcd
from functools import lru_cache
import sys,json,hashlib
from pathlib import Path
from flint import fmpz_poly as Z
if not __debug__:raise RuntimeError('Enable assertions')
L=32
@lru_cache(None)
def one(n,d):
    assert 0<=n<L and d>=0
    return Z([1,1])**n*Z([1]+[0]*(L-1)+[1])**d
class B:
    # v[i+L*j]/s = coefficient times C(n,i)*C(d,j)
    __slots__=('n','d','v','s')
    def __init__(self,a):
        if not isinstance(a,list):a=[[a]]
        self.n=len(a[0])-1;self.d=len(a)-1
        assert all(len(row)==self.n+1 for row in a) and self.n<L
        self.s=lcm(*(q.denominator for row in a for q in row))
        self.v=Z([int(q*self.s)*comb(self.n,i)*comb(self.d,j) if i<=self.n else 0 for j,row in enumerate(a) for i,q in enumerate(row+[0]*(L-self.n-1))])
    @classmethod
    def raw(cls,n,d,v,s):
        assert 0<=n<L and d>=0 and s>0 and v.degree()<=n+d*L
        b=cls.__new__(cls)
        b.n,b.d,b.v,b.s=n,d,v,s
        return b
    def __mul__(self,other):
        if not isinstance(other,B):other=B(other)
        return B.raw(self.n+other.n,self.d+other.d,self.v*other.v,self.s*other.s)
    __rmul__=__mul__
    def __add__(self,other):
        if not isinstance(other,B):other=B(other)
        n=max(self.n,other.n);d=max(self.d,other.d)
        h=gcd(self.s,other.s);a=self.s//h;b=other.s//h
        return B.raw(n,d,self.v*one(n-self.n,d-self.d)*b+other.v*one(n-other.n,d-other.d)*a,a*other.s)
    __radd__=__add__
    def __sub__(self,other):return self+other*(-1)
    def __rsub__(self,other):return self*(-1)+other
    def diff(self):
        v=[]
        for j in range(self.d+1):
            t=L*j
            v.extend([(k+1)*self.v[t+k+1]-(self.n-k)*self.v[t+k] for k in range(self.n)])
            v.extend([0]*(L-self.n))
        return B.raw(self.n-1,self.d,Z(v),self.s)
    def pos(self):
        # Kronecker stride protected by every operation.
        return all(self.v[k+L*j]>0 for j in range(self.d+1) for k in range(self.n+1))
def mix(a,c,b):
    # Quadratic interpolation at 0,1/2,1. Output rows are Bernstein ordinates.
    return B([a,[2*y-(x+z)/2 for x,y,z in zip(a,c,b)],b])
def controls(t,a,b,N):
    x,u,p,w,g=a;X,U,P,W,G=b;h=t/N
    return [x,x+h*u/5,x+2*h*u/5+h*h*p/20,X-2*h*U/5+h*h*P/20,X-h*U/5,X],[w,w+h*g/3,W-h*G/3,W]
R=F('6578.137')*F('140.56362666731277');mu=F('398600.44')
b=F('.001888')*R**2/(2028*mu);cl=F('62.58262');ni=F(3228,2028);xa=F('.99999999')
def launch(top,T,V):
    # Uses the half-cosine spiral proved separately for the dry path.
    assert cl*cl< F('41.0898635')**2*R/mu
    assert (T-1).pos() and (F('1.17')-T).pos()
    assert (V-F('.53')).pos() and (F('.54')-V).pos()
    assert cl*(ni-1-top)/b>F(22,7)*F('10.86')/F('2.2')+F('1.5')+F('1.17')
    cap=1+top+b*F('2.67')/cl
    assert cap<ni and 1<1/xa<F('1.00001')**2
    assert (1/xa**2-F('.53')**2/xa)**2+((F('1.00001')-F('.53'))/F('1.5'))**2<(b/cap)**2
    assert F('41.0898635')*(1200-2028*top)/(86400*F('.001888'))<300
def load(d):
    assert set(d)=={'top','n','refs'} and d['top']==4451 and d['n']==2048 and len(d['refs'])==3
    assert all(set(a)=={'duration','knots'} and isinstance(a['duration'],str) and len(a['knots'])==2049 for a in d['refs'])
    assert all(len(v)==5 and all(isinstance(s,str) for s in v) for a in d['refs'] for v in a['knots'])
    t=[F(a['duration']) for a in d['refs']];p=[[list(map(F,row)) for row in a['knots']] for a in d['refs']]
    assert all(a[0][:2]==[xa,0] and a[-1][0]==1 and a[-1][1]>0 for a in p)
    return t,p
def proof(d):
    t,p=load(d);N=d['n'];top=F(d['top'],10**6)
    T=mix(*[[x] for x in t]);M=B([[F(0)],[top]])
    launch(top,T,mix(*[[a[0][3]] for a in p]))
    P=mix(*[[x*a[-1][1]] for x,a in zip(t,p)])
    W=mix(*[[a[-1][3]] for a in p])
    ell=F('1729.774')-991*M+650*M*M
    assert P.pos() and ell.pos() and ((P*P+(W*W-2)*T*T)*(10**6*mu)-T*T*R*ell*ell).pos()
    for i in range(N):
        pairs=[controls(x,a[i],a[i+1],N) for x,a in zip(t,p)]
        X,V=[mix(*z) for z in zip(*pairs)]
        assert V.pos() and (X-F('6378.137')/R).pos(),i
        assert (1-X).pos() if i<N-1 else X.diff().pos(),i
        Mbar=F('1.0000001')+M+b*T*B([[F(N-i,N),F(N-i-1,N)]])*(1/cl)
        A=X*X*X.diff().diff()*(N*N)-X*V*V*T*T+T*T
        H=X*(X*V).diff()*N*T
        f=X*X*T*T*b
        test=f*f-Mbar*Mbar*(A*A+H*H)
        assert test.n==28 and test.d==24
        assert test.pos(),('thrust',i)
    return dict(pieces=N,parameter_ppm=d['top'],thrust_degrees=[test.n,test.d],positive_thrust_coefficients=(test.n+1)*(test.d+1)*N,
          lower_units='m/s',lower_coeffs=['1729.774','-991','650'])
if __name__=='__main__':
    data=Path('family.json').read_bytes()
    print(json.dumps(dict(sha256=hashlib.sha256(data).hexdigest(),**proof(json.loads(data))),sort_keys=True,indent=2))
