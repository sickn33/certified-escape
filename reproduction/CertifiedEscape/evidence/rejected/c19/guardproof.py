"""Static checks, two Bernstein tests and MPFR contact inequalities."""
from angularproof import constants,check_polynomial,Path,R,RSOI,MU,json
from cert import wire,invoke
def verify():
    from identity import verify as identities
    identities()
    from compile_guard import check as centered
    from guardineq import prove
    prove(centered())
    from compile_focal import check as extra
    prove(extra())
    L,_,_=constants()
    assert check_polynomial()==[1,4,5,3,2]
    data=json.loads(Path('best.json').read_text())
    h=R(data['span'])
    assert h==R(.1)
    assert L>R(max(data['x']))>R(min(data['x']))>=L/256
    b=R('.001888')*RSOI**2/(2028*MU)
    amp=R('.0171');d0=R(12,25);m2=R(147,5200)
    assert amp-d0/200==m2*(1-d0)==R('.0147')
    assert all(min(amp-d/200,m2*(1-d))>=max(min(R('.01475'),R('.01475')*R(5,3)*(1-d)),min(R('.0125'),R('.025')*(1-d))) for d in [0,R(2,5),d0,R(1,2),1])
    D=R('1.75');Dt=R('1.6');Dq=R('.52')
    eps=R('.0005');k=R('.00021')
    assert h*b/(1+h)**2-m2*D/2>0
    assert R(1,200)>amp*h
    assert eps+k<R('.0008') and (b+eps+k)*L**2<2
    a=b/(1+h)+eps
    assert a>R('1.8')
    tc=R(16,25);fc=R(625,369)
    assert 1/(1-tc*tc)==fc and fc>R(4,3)
    assert 2*a-amp/2*(D+2*(Dt+2*tc*fc*Dq))>2*eps+4*k
    assert (1+tc)/(1-tc)>=3 and 2/fc<R('1.5')
    assert D*amp/2<R('.015') and 1-R('.015')/R('1.8')==R(119,120)
    assert L*L*amp*Dq/2<R('.0045')
    bound=1+R('.21')/4+R('.0045')
    assert R(4,3)*bound**2/a<4*k*1000
    assert all(bound**2<R('1.8')*(R('.84')+R('.3528')*p)*(1-p*p) for p in (0,tc))
    assert 2*bound**2/a<3-R('1.5')*R('.78')
    assert Path('grid.in').read_text().split()==wire().split()
    label,n,w=invoke(['./shape']).split()
    assert label=='SHAPE' and 0<int(n)<=2000000 and float(w)>0
    return L,a,eps,k
if __name__=='__main__':print('Contact comparison',*map(float,verify()))
