"""A polynomial lower envelope for the radius in a window before radial rest."""
from history import Q,Poly,B,good
assert __debug__
def advantage(a,h,j,k):
    # For 0<=s<=h, the return value evaluated at s^2 is a lower
    # bound for (x(t-s)-a)/s^2. The atom phi(v)=v H(v^2).
    assert Q('.945')<=a<1 and good(j,h) and k>0
    g=(1+a+a*a)*k*k-(1+a)/a**2
    assert g>0 and h*h*g<2
    H=Poly([1,-g/6,g*g/120])
    F=Poly([1,-g/2,g*g/24])
    assert 1-g*h*h/2>0
    # Integral H: accumulated phi up to v is (v^2/2)*J(v^2).
    J=Poly([1,-g/12,g*g/360])
    z=Poly([0,1])
    U=(1+H*H+z*k*k*J*J)*Q(1,2)
    I=Poly([a/(2*i+2) for i,a in enumerate(U.v)])
    C=Poly([g/2,-g*g/24])*(1-a)
    return C+J*((2*k*j-k*k-1)/2)-I*B
def test(a,h,j,k,co):
    p=advantage(a,h,j,k)
    w=Poly([0,1]);s=(1-w)*h
    def val(f,t):
        out=Poly(0)
        for c in f.v[::-1]:out=out*t+c
        return out
    # Cancel the common factor (1-w)^2.
    f=Poly(co)
    assert f.min()>=0 and 1-a-sum(abs(v) for v in co)>0
    assert (h*h*val(p,s*s)-(1+w)*(1+w)*val(f,1-w*w)).min()>=0
    z=Poly([0,1])
    return (1-z)*(1-z)*val(f,1-z)
def proposed(a,h,j,k):
    import numpy as np
    from scipy.optimize import linprog
    from numpy.polynomial import polynomial as npoly
    p=advantage(a,h,j,k)
    w=np.linspace(0,1,501)
    t=1-w*w
    upper=npoly.polyval(((1-w)*float(h))**2,[float(v) for v in p.v])*float(h)**2/(1+w)**2
    mat=np.array([t**i for i in range(3)]).T
    solution=linprog(-np.sum(mat*(w*t*t)[:,None],0),A_ub=np.stack([m for m in mat]),b_ub=upper,bounds=[(0,None)]*3,method='highs')
    assert solution.success
    co=[Q(round(10**9*x),10**9) for x in solution.x]
    for i in range(30):
        try:return co,test(a,h,j,k,co)
        except AssertionError:co=[v*Q(99,100) for v in co]
    raise ValueError('no lower envelope')
from history import R0,RSOI,kernel,C
def augmented(row):
    x,h,j=map(Q,row[:3])
    assert Q('.945')<=x<1 and 0<h<=Q('.8') and good(j,h)
    assert Q(2,3)>R0/RSOI
    k,F,U=map(Poly,row[3:6])
    gain=test(x,h,j,Q(row[6]),list(map(Q,row[7])))
    assert k.min()>0 and F.min()>0 and U.min()>0
    z=Poly([0,1])
    g=(1+x+x*x)*k*k-(1+x)/x**2+gain*((1+2*x)*k*k+3)
    assert g.min()>0
    Phi=F+2*z*F.diff()
    comp=6*F.diff()+4*z*F.diff().diff()+h*h*g*F
    assert Phi.min()>0 and F.v[0]==1
    G=Poly([a/(i+1) for i,a in enumerate((F*k).v)])
    A=G.end()
    sq=U*U-F*F-h*h*z*G*G
    assert A>0 and sq.min()>=0
    # In the previous window x>=a. A preliminary bound at the instant
    # with p=0 gives J<=2. Integrating backwards gives p>=-h*(1-w)*acc.
    assert min(max(J,A0+(1-x)*D0) for J,A0,D0 in kernel())<=2
    acc=(2+2*h)**2/x**3+1
    assert (2*x*k*F-h*h*acc/4*G).min()>=0
    # Leverage in the joint thrust ball. The exact support weight increases
    # with w. After replacing the cumulative throttle, absorb its radius term.
    thrust_low=B/(Q('1.004')+Q('.032')*h)
    assert (2*U*comp+h**4*z*(1+x)*G*G*thrust_low).min()>=0
    # Substitute z=w^2 and include the remaining factor w. A degree-four
    # geometric sum is an upper bound on the reciprocal of 1+b*h*(1-w)/C.
    a=[Q(0)]*(2*len(U.v))
    a[1::2]=U.v
    S=Poly(a)
    aux=Poly([B*h/C,-B*h/C])
    inv=1-aux+aux*aux-aux*aux*aux+aux*aux*aux*aux
    numerator=(F*(k*k+1)).integral()/2 + B*(S*inv).integral()
    # The inlet on this problem has 1<=n<=1.004 by normalization.
    coeff=B*(S*Poly([1-Q('.004')-Q('.064')*h,Q('.064')*h])).integral()
    assert numerator>0 and coeff>0
    return (x,j,numerator/A,Phi.end()/(A*h*h),coeff/A)
