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
def apply(s):
    # Bernstein interpolation at equidistant nodes with the last input dimension left intact.
    n=len(s)-1
    if n==0:return B(list(s))
    z=change(n)
    return B([[sum(a*b for a,b in zip(row,col)) for col in zip(*s)] for row in z])
@lru_cache(None)
def change(n):
    from flint import fmpq_mat
    M=fmpq_mat([[comb(n,k)*j**k*(n-j)**(n-k) for k in range(n+1)] for j in range(n+1)])
    I=M.inv()*n**n
    return [[F(str(I[i,j])) for j in range(n+1)] for i in range(n+1)]
def restrict(q,a,b):
    # q depends on the parameter alone. Reinterpolate its restriction with the same degree.
    assert q.n==0 and 0<=a<=b<=1 and q.d>0
    v=[]
    for i in range(q.d+1):
        m=a+(b-a)*F(i,q.d)
        v.append([sum(F(int(q.v[k*L]),q.s)*m**k*(1-m)**(q.d-k) for k in range(q.d+1))])
    return apply(v)
def interp_value(q,j,n):
    t=F(j,n)
    return sum(F(int(q.v[k*L]),q.s)*t**k*(1-t)**(q.d-k) for k in range(q.d+1))
