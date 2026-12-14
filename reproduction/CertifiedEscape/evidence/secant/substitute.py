"""Independent grid check by clearing the square root after checking signs.
Substitute the power polynomials for the radius and velocities before enclosing.
"""
from pathlib import Path
import json,hashlib
from radial import Q,P,s,hermite,pos,table,rat
if not __debug__:raise RuntimeError('No optimized mode')
def binary(v):return Q(*float(v).as_integer_ratio())
def check():
    grid=Path('best.json').read_bytes()
    assert hashlib.sha256(grid).hexdigest()=='3ee48af8a2be0b887d118162129c6c21f06d72299cb1989dcdcfd2d15eb24aa9'
    f=json.loads(grid)
    h=binary(f['span']);assert h==binary(.1)
    xs,zs=[[binary(j) for j in f[n]] for n in ('x','z')]
    assert len(xs)==19 and len(zs)==21 and zs[10]==0
    assert all(c<d for g in [xs,zs] for c,d in zip(g,g[1:]))
    def basis(U,i,v):
        t=(v-U[i])/(U[i+1]-U[i])
        return (1-t)*(1-2*t),4*t*(1-t),t*(2*t-1)
    a=json.loads(Path('improved.json').read_text())
    rows=table(a['knots'],5);dt=rat(a['duration'])/4096
    assert len(rows)==4097 and dt>0
    total=0
    for k in range(2842,4096):
        x,p,w=hermite(rows[k],rows[k+1],dt)
        V=p*p+w*w
        assert pos(p) and pos(w) and pos(x-xs[0]) and pos(xs[-1]-x)
        assert pos(zs[-1]**2*V-p*p)
        n=0
        for i in range(18):
            if pos(x-xs[i+1]) or pos(xs[i]-x):continue
            u=basis(xs,i,x)
            for j in range(10,20):
                if pos(p*p-zs[j+1]**2*V) or pos(zs[j]**2*V-p*p):continue
                l=basis(zs,j,s)
                G=[sum(u[r]*l[t][v]*(binary(f['H'][2*i+r][2*j+t])-binary(f['U'][2*i+r][2*j+t]))/h for r in range(3) for t in range(3)) for v in range(3)]
                cap=-(Q(69,20)+Q(31,10)*(k-2842+s)/1254)
                A=(cap-G[0])*V-G[2]*p*p
                B=G[1]*p
                # A > B sqrt(V) on the entire segment, even across a grid interface.
                test=A*A-B*B*V
                assert (pos(A) and (pos(-B) or pos(test))) or (pos(-B) and pos(-test)),(i,j,k)
                n+=1
        assert n>=1
        total+=n
    print('SUBSTITUTED_SLOPE',total)
if __name__=='__main__':check()
