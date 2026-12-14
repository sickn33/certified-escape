"""Exact rational certificates for the deadline problem, with a split at radial rest."""
from power import *
def launch_arc(T,knot):
    x,u,_,w,_=knot
    wmax=R("1.6965")
    assert T>0 and x==R(".99999999") and u==0 and R("1.001")<w<wmax
    assert R("62.58")**2<C0**2<C2 and NF+B*T/C0<R("1.04")
    assert 0<RE<RI<RS*x<RS
    qi=R("11.86");qa=R("1.001");ni=R(3228,2028);ns=R("1.4")
    assert 11**2<RS/RI<qi**2 and 1<1/x<qa**2
    ramp=R(".0001")
    assert (2*qi*ramp*RS/RI)**2+R(1,4)<1<(B/ni)**2
    assert 4*ramp<62*(ni-ns)/ni
    k=R(1,5)
    assert 6*k*k+4*k*k/(11-qa)<R(".4")
    assert R(".4")**2+k*k<(B/ni)**2
    def exp_bound(v):
        assert 0<=v<3
        return 1+v+v*v/(2*(1-v/3))
    # Reconstruct the mass along the acceleration ramp backwards. The closer
    # to its terminal speed, the shorter the remaining duration.
    for j in range(128):
        lo=1+(wmax-1)*j/128;hi=1+(wmax-1)*(j+1)/128
        maxrad=max(abs(x**(-2)-a*a/x) for a in (lo,hi))
        a2=maxrad**2+R(1,16)
        assert a2<R("1.90")**2
        n=R("1.04")*exp_bound(R("1.90")*4*(wmax-lo)/R("62.58"))
        assert a2*n*n<B*B
    cost=qi-1+4*k+R("1.90")*4*(wmax-1)
    assert R("1.04")*exp_bound(cost/R('62.58'))<ns
def certify(data):
    assert set(data)=={'target','segments'} and len(data['segments'])==2
    assert type(data['target']) is int and 1<=data['target']<=25
    parts=[]
    for seg in data['segments']:
        assert set(seg)=={'duration','knots'} and isinstance(seg['duration'],str)
        assert all(len(k)==5 and all(isinstance(z,str) for z in k) for k in seg['knots'])
        assert R(seg['duration'])>0 and len(seg['knots'])>=2
        parts.append((R(seg['duration']),[list(map(R,k)) for k in seg['knots']]))
    T=parts[0][0]+parts[1][0]
    assert parts[1][0]==R(data['target'],100)
    launch_arc(T,parts[0][1][0])
    left=parts[0][1][-1];right=parts[1][1][0]
    assert all(left[j]==right[j] for j in (0,1,3)) and left[1]==0
    x,p,_,w,_=parts[1][1][-1]
    assert x==1 and p>0
    energy=(p*p+w*w-2)*MU/RS
    assert energy>0
    nm=isqrt(int(energy*10**24))
    smallest=[None]*5;where=[None]*5
    def positive(test,idx,side,i):
        lo=test.lower()
        assert lo>0,('nonpositive Bernstein control',idx,side,i,lo)
        if smallest[idx] is None or lo<smallest[idx]:
            smallest[idx]=lo;where[idx]=[side,i]
    elapsed=R(0)
    for side,(duration,knots) in enumerate(parts):
        h=duration/(len(knots)-1)
        for i,(a,b) in enumerate(zip(knots,knots[1:])):
            r,p,dp,w,dw=hermite(a,b,h)
            positive(r-RE/RS,0,side,i)
            if side==0 or i<len(knots)-2:positive(1-r,1,side,i)
            else:positive(p,2,side,i)
            positive(w,3,side,i)
            m=P([NF+B*(T-elapsed-i*h)/C0,-B*h/C0])
            x2=r*r
            radial=x2*dp-r*w*w+1
            transverse=x2*dw+r*p*w
            f=x2*x2*(B*B)-m*m*(radial*radial+transverse*transverse)
            positive(f,4,side,i)
        elapsed+=duration
    assert elapsed==T
    return dict(target=data['target'],pieces=sum(len(q)-1 for _,q in parts),exit_floor_nm_s=nm,lower_um_s=nm//1000,lower_bounds_times_1e24=smallest,minimum_index=where)
if __name__=='__main__':
    for f in sys.argv[1:]:
        data=certify(json.loads(Path(f).read_text()))
        print(json.dumps(data),flush=True)
