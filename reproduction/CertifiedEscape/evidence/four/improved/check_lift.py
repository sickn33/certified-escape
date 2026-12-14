"""Independent rational calculation of both time-history inequalities with FLINT.

The short-window comparison is integrated in physical lag. Positivity on [0,1]
is tested by a positive-half-line substitution. No floating point operations.
"""
from pathlib import Path
import json
from fractions import Fraction
from flint import fmpq as Q,fmpq_poly as P
if not __debug__:raise RuntimeError('Assertions required')
z=P([0,1])
def rat(x):
    a=Fraction(x)
    return Q(a.numerator,a.denominator)
def poly(a):
    assert type(a)==list and a
    return P(list(map(rat,a)))
def sign(p,strict=False):
    # (1+y)^d p(y/(1+y)). Handle the endpoint y=infinity separately.
    d=p.degree()
    if d<0:return not strict
    assert d<=192
    q=P([p[d]])
    for i in reversed(range(d)):q=q*z+p[i]*(1+z)**(d-i)
    return (p(0)>0 and p(1)>0 if strict else p(0)>=0 and p(1)>=0) and all(t>=0 for t in q.coeffs())
def integrate(p):return p.integral()(1)
def check(row,expected,b):
    assert len(row)==8
    a,h,j=map(rat,row[:3])
    k,f,u=map(poly,row[3:6])
    c=rat(row[6]);g=poly(row[7])
    assert Q(945,1000)<=a<1 and 0<h<=Q(4,5) and c>0
    assert j>2*h and 3*(j-2*h)**2>2
    r=(j*h)**2;u0=1+3*r*(j*j-1)/4
    assert u0>0 and u0*u0>=(1+r)**3
    d=(1+a+a*a)*c*c-(1+a)/a**2
    assert 0<d*h*h<2
    # phi, its integral and a polynomial upper bound on the integral
    # of the norm of the two adjoint components.
    phi=z-d*z**3/6+d*d*z**5/120
    I=phi.integral()
    num=z*z+phi**2+4*c*c*I**2
    assert num[0]==num[1]==0
    R=(P(num.coeffs()[1:])/2).integral()
    adv=(1-a)*(1-phi.derivative())+(2*c*j-c*c-1)*I-b*R
    assert sign(g) and sum(abs(rat(x)) for x in row[7])<1-a
    t=h*(1-z)
    surplus=adv(t)-(1-z*z)**2*g(1-z*z)
    q,r=divmod(surplus,(1-z)**2)
    # Use two half intervals. Trailing zero coefficients in another
    # representation may change the degree of a sufficient sign test.
    assert r==0 and sign(q(z/2)) and sign(q((1+z)/2))
    # Main long interval, with the strengthened coefficient.
    pref=(1-z)**2*g(1-z)
    G=(1+a+a*a)*k**2-(1+a)/a**2+pref*((1+2*a)*k**2+3)
    w=f+2*z*f.derivative()
    assert f(0)==1 and all(sign(p,True) for p in (k,f,u,G,w))
    H=(k*f).integral()
    assert H[0]==0
    v=P(H.coeffs()[1:])
    assert sign(u**2-f**2-h*h*z*v**2)
    bound=(2+2*h)**2/a**3+1
    assert sign(2*a*k*f-h*h*bound*v/4)
    coeff=6*f.derivative()+4*z*f.derivative().derivative()+h*h*G*f
    assert sign(2*u*coeff+h**4*z*(1+a)*v**2*b/(Q(1004,1000)+Q(32,1000)*h))
    xi=b*h*(1-z)/Q(62583,1000)
    upper=sum((-xi)**i for i in range(5))
    assert upper*(1+xi)==1+xi**5
    main=integrate(z*f(z*z)*(1+k(z*z)**2)+b*z*u(z*z)*upper)
    slope=b*integrate(z*u(z*z)*(1-Q(4,1000)-Q(64,1000)*h*(1-z)))
    assert main>0 and slope>0 and H(1)>0
    result=[a,j,main/H(1),w(1)/(h*h*H(1)),slope/H(1)]
    assert result==list(map(rat,expected))
def check_all():
    from sections import extra,slabs,target,settings
    from original import slabs as before
    from report import run,edges
    from grid import RSOI,MU
    from lift import augmented
    from negative4 import rejects
    import copy
    b=Q(1888,10**6)*rat(RSOI)**2/(2028*rat(MU))
    rows=json.loads(Path('polished.json').read_text())
    assert len(rows)==len(extra()) and len(rows) in (44,168)
    for row,expected in zip(rows,extra()):check(row,expected,b)
    for name,i,x in [('wrong-gain',7,['1/2']),('infeasible-atom',6,'0'),('negative-gain',7,['-1/100'])]:
        bad=copy.deepcopy(rows[0]);bad[i]=x
        rejects(name,lambda:augmented(bad))
        rejects('FLINT-'+name,lambda:check(bad,extra()[0],b))
    h=target();p=slabs(h);q=before(h)
    assert len(p)==len(q)==256 and p[-1]==q[-1]
    count=0
    for (a,d,f,g,k),(A,D,F,G,K) in zip(p,q):
        assert a==A and d==D
        assert all(f+g*r+k*u<=F+G*r+K*u for r in (a,d) for u in (0,1))
        if (f,g,k)!=(F,G,K):
            count+=1
            assert a>=Fraction(1,2) and d<=Fraction(7,8)
    assert count>0
    assert run('affine.net','edges',extra=edges())[0]=='EDGES'
    print('HISTORY_CROSSCHECK',h,'rows',len(rows),'tighter_slabs',count,'unchanged_endpoint_and_affine',flush=True)
if __name__=='__main__':check_all()
