"""Lower bound on the dry trace of every graph with a strict contact margin.
This artificial path cannot be used as evidence for physical attainability.
"""
import json,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'witness'))
from verify import R,P,hermite,B,C0,NF,RS,RE,MU,isqrt,launch
if not __debug__:raise RuntimeError('Assertions required')
eta=R('0.000999999')
def check(data,eps=eta):
    assert set(data)=={'duration','knots'} and len(data['knots'])==4097
    assert isinstance(data['duration'],str) and all(len(row)==5 and all(type(z)==str for z in row) for row in data['knots'])
    assert 0<eps<R('.001')
    T=R(data['duration']);knots=[list(map(R,r)) for r in data['knots']]
    h=T/4096;launch(T,knots[0])
    x,u,_,w,_=knots[-1]
    assert x==1 and u>0
    energy=(u*u+w*w-2)*MU/RS
    endpoint=isqrt(int(energy*10**24))
    assert energy>R("1.730022421")**2
    smallest=[None]*6;where=[-1]*6
    def positive(test,idx,k):
        lo=test.lower()
        assert lo>0,('nonpositive Bernstein control',idx,k,lo)
        if smallest[idx] is None or lo<smallest[idx]:
            smallest[idx]=lo;where[idx]=k
    for i,(a,b) in enumerate(zip(knots,knots[1:])):
        r,p,dp,w,dw=hermite(a,b,h)
        positive(r-RE/RS,0,i)
        if i<4095:positive(1-r,1,i)
        else:positive(p,2,i)
        positive(w,3,i)
        m=P([NF+B*(T-i*h)/C0,-B*h/C0])
        x2=r*r
        radial=x2*dp-r*w*w+1
        transverse=x2*dw+r*p*w
        norm=radial*radial+transverse*transverse
        N=p*radial+w*transverse
        V=p*p+w*w
        positive(N,4,i)
        # 2t/(V+t^2) <= 1/sqrt(V). Only positivity of t is needed.
        t=R(isqrt(int(10**14*(V.start()+V.end())/2)),10**7)
        assert t>0
        A=x2*x2*(B*B)-m*m*(norm+x2*x2*(eps*eps/4))
        positive((V+t*t)*A+2*t*eps*m*m*x2*N,5,i)
    return dict(pieces=4096,trace_floor_nm_s=endpoint,rate=str(eps),
                lower_bounds_times_1e24=smallest,minimum_index=where,
                order=['inner_radius','outer_except_final','final_radial_speed','transverse_speed','work','disk'])
if __name__=='__main__':print(json.dumps(check(json.loads(Path('strict.json').read_text())),indent=2))
