"""Exact necessary inbound graph, compact radial domain. No training code is imported."""
import math,json,sys
from pathlib import Path
import numpy as np
from flint import fmpq as Q,fmpq_mpoly_ctx as MPC,fmpz_mat
from fractions import Fraction as R
from grid import MU,RSOI
from math import comb,lcm
if not __debug__:raise RuntimeError('Assertions required')
C=MPC.get(('r','s','d'))
r,s,d=C.gens()
def exact(x):return Q(x.numerator,x.denominator)
hg=exact(R(.1));assert Q(1,10)<hg<Q(101,1000)
L=Q(1000003,1000000);eta=Q(1,1000);eps=Q(5001,10**7)
b=exact(R('.001888')*RSOI**2/(2028*MU))
c2=exact(R('41.0898635')**2*RSOI/MU)
k2=2*L**3*b**2/(hg**2*c2)
u=Q(4,5)*r;q=Q(13,20)*s;n=1+hg*d;y=1-u**2
def model(z):
    deg=z['deg']
    assert len(deg)==3 and all(type(x)==int and 1<=x<=12 for x in deg)
    vals=z['w']
    assert len(vals)==math.prod(t+1 for t in deg) and all(type(v)==int and abs(v)<=10**12 for v in vals)
    def line(x,m):return [comb(m,i)*x**i*(1-x)**(m-i) for i in range(m+1)]
    blocks=[line(x,m) for x,m in zip((r,s,d),deg)]
    return sum(Q(w,10**12)*f for w,f in zip(vals,[a*t*h for a in blocks[0] for t in blocks[1] for h in blocks[2]]))
def tests(A,full=True):
    Au,Aq,Ad=A.derivative(0)*Q(5,4),A.derivative(1)*Q(20,13),A.derivative(2)
    D=(b+eps*n)*L**2*y**2+n*((1-q)*y-u*A)
    P=y+u*Aq
    N=b*hg*L**2*y**2+u*n**2*Ad
    E=(3+u**2)*A+u*y*Au-2*u*q
    K0=(2*b+eta*n)*L**2*y**3
    K=K0-n*u*E
    assert 2*eps>eta and 0<b<2 and 62**2<c2<63**2
    assert (1+hg)*L**2<Q(112,100) and L<Q(101,100)
    assert 2*L*Q(16,25)*(1+hg)**2<4*Q(8,100)*hg**2*c2
    yield 'H', [D-Q(8,100)*n*L**2*y**2]
    yield 'ang', [P]
    yield 'mass', [N]
    yield 'dm', [n**2*L**2*y**2-N]
    yield 'drift',[K]
    V=n**2*D*E*(K0+K)+2*K0**2*n**2*q*u*P**2
    yield 'tail',[-V.subs({'d':1})]
    W=V-u*k2*N**2*y**4
    if full:yield 'powered',[-W,4*k2*N**2*y**4*K**2*n*D-W**2]
def ordinates(poly):
    # For power coefficient a_j the univariate Bernstein coefficient at i
    # receives a_j * binom(i,j)/binom(n,j) for each j<=i. All three matrix
    # products are over integers after multiplication by positive constants.
    assert not poly.is_zero()
    ns=list(map(int,poly.degrees()))
    a=np.full(tuple(k+1 for k in ns),0,dtype=object)
    terms=poly.to_dict()
    scale=1
    for v in terms.values():scale=lcm(scale,int(v.denominator))
    for pos,v in terms.items():
        a[tuple(int(j) for j in pos)]=v.numerator*(scale//int(v.denominator))
    for i,k in enumerate(ns):
        if k<1:continue
        L1=lcm(*(comb(k,j) for j in range(k+1)))
        M=fmpz_mat([[comb(h,j)*L1//comb(k,j) for j in range(k+1)] for h in range(k+1)])
        old=np.moveaxis(a,i,0)
        m=fmpz_mat(k+1,a.size//(k+1),old.ravel().tolist())
        result=np.array((M*m).entries(),dtype=object).reshape(old.shape)
        a=np.moveaxis(result,0,i)
        scale*=L1
    # Positive common scaling for the sign test. Floor every coefficient.
    peak=max(abs(int(t)) for t in a.flat)
    sh=max(0,peak.bit_length()-58)
    lower=np.fromiter((int(t)>>sh for t in a.flat),np.int64,count=a.size).reshape(a.shape)
    assert -2**58<lower.min() and lower.max()<2**58
    return lower
def halves(a,axis):
    # All numbers stay in [-2^58,2^58]. Signed floor gives valid lower bounds.
    v=np.moveaxis(a,axis,0)
    left=np.empty_like(v);right=np.empty_like(v)
    for k in range(len(left)):
        left[k]=v[0];right[-1-k]=v[-1]
        if len(v)>1:v=(v[:-1]+v[1:])>>1
    return np.moveaxis(left,0,axis),np.moveaxis(right,0,axis)
def check(pair,maxdepth=44,cap=30000):
    stack=[(pair,())];tested=0;deep=0
    while stack:
        both,split=stack.pop();tested+=1;deep=max(deep,len(split))
        if any(np.min(M)>0 for M in both):continue
        if tested>cap or deep>maxdepth:
            box=[[0.,1.] for i in range(3)]
            for j,d in split:box[j][1-d]=sum(box[j])/2
            raise ValueError(('unclosed',tested,deep,box))
        # The choice of axis is immaterial to coverage. Use local curvature.
        best=both[-1]
        def weight(i):
            if best.shape[i]<3:return 0
            return float(np.max(np.abs(np.diff(best,2,axis=i))))*best.shape[i]**2
        k=max(range(3),key=weight)
        if not weight(k):k=len(split)%3
        parts=[halves(M,k) for M in both]
        for j in (0,1):stack.append(([p[j] for p in parts],split+((k,j),)))
    return tested,deep
def prove(data):
    net=model(data)
    for name,p in tests(net):
        print('SIGN',name,list(map(int,p[-1].degrees())),flush=True)
        a=[ordinates(q) for q in p]
        print('CLOSED',name,*check(a),flush=True)
    print('COMPACT_GUARD_PASS',flush=True)
if __name__=='__main__':prove(json.loads(Path(sys.argv[1]).read_text()))
