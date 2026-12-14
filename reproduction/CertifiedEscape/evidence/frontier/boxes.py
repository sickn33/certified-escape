"""Independent fixed-point replay of the speed bound over angle and terminal mass.
Uses the integer tanh primitive also used for isolated mass slices.
"""
from integer_tent import R,Path,json,Section,I,zero,one,U,S
if not __debug__:raise RuntimeError('No optimized mode')
def table(tag):
    rows=[list(map(int,r.split())) for r in Path(tag+'.patch').read_text().splitlines()]
    assert len(rows)==7 and all(len(row)==8 for row in rows)
    assert all(0<=v<=100000 for row in rows for v in row)
    assert not any(rows[0]) and all(row[0]==row[-1]==0 for row in rows)
    return rows
def check(tag,k,upper,slope,top):
    rows=table(tag)
    g=Section(Path('.'),tag,0)
    assert len(g.net)==3
    d=json.loads(Path('best.json').read_text())
    h=R(d['span'])
    radial=(1-g.x[17])/(g.x[18]-g.x[17])
    def at(x):
        a,b,c=x
        return (1-radial)*(1-2*radial)*R(a)+4*radial*(1-radial)*R(b)+radial*(2*radial-1)*R(c)
    coef={}
    for key in ('U','H'):
        V=[at(row) for row in zip(*d[key][-3:])]
        for j in range(10,20):
            a,b,c=V[2*j:2*j+3]
            coef[key,j]=[I(t) for t in (a,4*b-3*a-c,2*a+2*c-4*b)]
    q={j:R(0) for j in range(10,21)}
    for j in range(11,19):
        q[j]=((1-radial)*rows[5][j-11]+radial*rows[6][j-11])/10**6
    offset=R(k,10**6);A=R(upper,1000);K=R(slope);maxm=R(top,10**6)
    assert 0<top<=5600 and 0<=k<=250 and (maxm+offset)/h<R(3,50)
    assert 0<K<5000 and A-K*maxm>0
    def compact(m):return (m+offset)/(m+offset+R(1,20))
    def calc(j,t,a,b):
        m=I.span(a,b);z=I(g.z[j]);dz=I(g.z[j+1]-g.z[j])
        d=(m+I(offset))*I(1/h)
        u,v,w=coef['U',j];U0=u+t*(v+t*w);Ut=v+2*t*w
        u,v,w=coef['H',j];U1=u+t*(v+t*w);Vt=v+2*t*w
        fv=U0+d*(U1-U0);ft=Ut+d*(Vt-Ut);fm=(U1-U0)*I(1/h)
        s=I.span(compact(a),compact(b))
        layer=[(one,zero,zero),(z+t*dz,dz,zero),(s,zero,20*(1-s)*(1-s))]
        for idx,weights in enumerate(g.net):
            output=[]
            for row,bias in weights:
                value=bias;dt=dm=zero
                for c,(x,y,r) in zip(row,layer):
                    value+=c*x;dt+=c*y;dm+=c*r
                if idx<2:
                    value=value.tanh();mult=1-value*value
                    dt*=mult;dm*=mult
                output.append((value,dt,dm))
            layer=output
        dq=I(q[j+1]-q[j]);Q=I(q[j])+t*dq
        speed=I(A)-m*I(K);v2=I(1/(U*10**6))
        return (fv+value-Q*(1+8*d)-v2*speed*speed,
                ft+dt-dq*(1+8*d),fm+dm-Q*I(8/h)+v2*2*speed*I(K))
    cells=[(j,R(0),R(1),R(0),maxm) for j in range(10,20)]
    nodes=0;worst=-S*10
    while cells:
        nodes+=1
        assert nodes<25000
        j,a,b,r,t=cells.pop()
        val,dt,dm=calc(j,I.span(a,b),r,t)
        if val.h<0:
            worst=max(worst,val.h)
            continue
        p=dt.choose(a,b);m=dm.choose(r,t)
        c0=calc(j,I(p),m,m)[0]
        if c0.l>0:raise ValueError((j,p,m))
        d1=dt*I.span(a-p,b-p);d2=dm*I.span(r-m,t-m)
        bound=c0+d1+d2
        if bound.h<0:
            worst=max(worst,bound.h)
        elif d1.h>=d2.h:cells.extend([(j,a,(a+b)/2,r,t),(j,(a+b)/2,b,r,t)])
        else:cells.extend([(j,a,b,r,(r+t)/2),(j,a,b,(r+t)/2,t)])
    assert worst<0
    return nodes,worst
if __name__=='__main__':
    import sys
    print('FRONTIER_INTEGER_PASS',*check(sys.argv[1],*map(int,sys.argv[2:])))
