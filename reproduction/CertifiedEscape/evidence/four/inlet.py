"""Upper speed at every zero of radial velocity. All operations are rational."""
from fractions import Fraction as Q
import math
from functools import lru_cache
def root_up(x):
    k=10**14
    y=Q(math.isqrt(int(k*k*x))+1,k)
    assert y*y>x
    return y
@lru_cache(None)
def kernel():
    # Physical b<2, and the departure angular momentum is below 5/6.
    assert 3*Q(5,6)**2>2 and Q(5,6)**2 * Q('140.56362666731277')>1
    R=[]
    for h in [Q(j,100) for j in range(10,73,3)]:
        for a in map(Q,['1.73','1.79','1.85','1.91']):
            s=(a*h)**2
            F=((1+s)*root_up(1+s)-1)/(3*s)
            R.append((Q(5,6)+2*h,(a*a+1+4*F)/(2*a),1/(a*h*h)))
    return R
@lru_cache(None)
def energy(x):
    assert Q(1,8)<=x<=1
    j=min(max(j0,A+(1-x)*B) for j0,A,B in kernel())
    assert j>Q(3,2)
    return (j/x)**2-2/x
