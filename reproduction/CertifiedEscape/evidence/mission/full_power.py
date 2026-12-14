"""Exact endpoint and bridge checks for the constant full-throttle realization.
The inverse-dynamics final arcs are rechecked separately, by exact sign tests.
"""
from fractions import Fraction as Q
from pathlib import Path
import json,sys,hashlib
if not __debug__:raise RuntimeError('No optimized mode')
R=Q('6578.137')*Q('140.56362666731277');mu=Q('398600.44')
b=Q('.001888')*R**2/(2028*mu)
c2=Q('41.0898635')**2*R/mu
ni=Q(3228,2028);xa=Q('.99999999')
def days():
    # c R/(b V) = 2028 ve/F, where ve is in km/s and F in kN.
    return Q('41.0898635')*1200/(Q('.001888')*86400)
def spiral(k=Q('1.10'),ramp=Q('1.5')):
    assert k>0 and ramp>0
    cl=Q('62.58262');ch=Q('62.582621')
    assert cl*cl<c2<ch*ch and 0<b<2
    qi2=R/Q('6578.137');qa2=1/xa
    assert Q('11.85')**2<qi2<Q('11.86')**2 and 1<qa2<Q('1.00001')**2
    dl,dh=Q('10.84'),Q('10.86')
    assert Q('11.85')-Q('1.00001')>dl and Q('11.86')-1<=dh
    # q>=1 and (q-1)/q^4 <= 27/256. On the positive cosine half q>6.
    ar=Q('.45')
    assert 4*k*k/dl<ar and 24*k*k*Q(27,256)/dl+4*k*k/(dl*6**3)<ar
    assert ar**2+k**2<(b/ni)**2
    # The half-cosine spiral fits before the final two arcs with time left for a circular wait.
    tmax=Q(22,7)*dh/(2*k)
    tmin=cl*(ni-1)/b
    assert tmax+ramp+Q('1.166')<tmin
    assert (days()*86400)**2==c2*(ni-1)**2*R**3/(b**2*mu)
    assert Q('302.273595')<days()<Q('302.273596')
    return tmax,ramp
def join(parts,k=Q('1.1'),ramp=Q('1.5')):
    tmax,ramp=spiral(k,ramp)
    duration=sum(Q(a['duration']) for a in parts)
    assert 0<duration<Q('1.166')
    x,p,_,w,_=map(Q,parts[0]['knots'][0])
    assert x==xa and p==0 and Q('.53')<w<Q('1.667')
    # The monotone ramp stays between w and qa. Its signed radial cost is monotone in w.
    rad=abs(1/xa**2-w*w/xa)
    trans=max(abs(w-1),abs(w-Q('1.00001')))/ramp
    mass=1+b*(duration+ramp)/Q('62.58262')
    assert mass<ni and rad*rad+trans*trans<(b/mass)**2
    return dict(wait_floor_microtime=int((Q('62.58262')*(ni-1)/b-tmax-ramp-duration)*10**6),
                arc_pieces=sum(len(a['knots'])-1 for a in parts))
def checks():
    states={}
    for t in (0,5,8,10,12):
        path=Path('../witness/improved.json') if t==0 else Path('../four/path/results/arc%02d.json'%t)
        raw=path.read_bytes()
        record=json.loads(raw)
        parts=[record] if t==0 else record['segments']
        result=join(parts)
        assert result['arc_pieces']==(4096 if t==0 else 768)
        if t:
            left,right=parts
            assert Q(right['duration'])==Q(t,100)
            assert all(Q(left['knots'][-1][i])==Q(right['knots'][0][i]) for i in (0,1,3))
        assert result['wait_floor_microtime']>0
        result['sha256']=hashlib.sha256(raw).hexdigest()
        states[t]=result
    return dict(flights=states,full_days_exact=str(days()))
if __name__=='__main__':print(json.dumps(checks(),sort_keys=True,indent=2))
