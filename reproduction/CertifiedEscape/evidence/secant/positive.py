"""Independent positive squared-speed test on the whole grid, including its constant mass tail."""
from fractions import Fraction as Q
import hashlib,json,sys
from pathlib import Path
if not __debug__:raise RuntimeError('Assertions required')
def bezier(triple):
    a,b,c=triple
    return (a,2*b-(a+c)/2,c)
def bisect(row):
    head=[];tail=[]
    while row:
        head.append(row[0]);tail.append(row[-1])
        row=[(x+y)/2 for x,y in zip(row,row[1:])]
    return head,tail[::-1]
def transpose(rows):
    return [list(u) for u in zip(*rows)]
def lower(sheet,budget=24):
    if all(v>0 for row in sheet for v in row):return 1
    assert min(sheet[i][j] for i in [0,-1] for j in [0,-1])>0 and budget>0
    a,b=zip(*(bisect(row) for row in sheet))
    return 1+lower(transpose(a),budget-1)+lower(transpose(b),budget-1)
def check(g,floor):
    assert floor>Q(691,10000)+Q(45,10000)
    x,z=[list(map(Q,g[f])) for f in ('x','z')]
    assert len(x)==19 and len(z)==21 and 0<x[0] and z[0]==-1 and z[-1]==1
    assert all(a<b for row in (x,z) for a,b in zip(row,row[1:]))
    count=0
    for name in ('U','H'):
        V=[[Q(a)-floor for a in row] for row in g[name]]
        assert len(V)==37 and all(len(row)==41 for row in V)
        for i,(l,r) in enumerate(zip(x,x[1:])):
            for j in range(20):
                # Write 2 + x*(W_grid-floor) in Bernstein form of degrees (3,2).
                mat=[bezier(row[2*j:2*j+3]) for row in V[2*i:2*i+3]]
                box=[]
                for column in zip(*mat):
                    a,b,c=bezier(column)
                    box.append([2+l*a,2+(2*l*b+r*a)/3,2+(l*c+2*r*b)/3,2+r*c])
                count+=lower(box)
    return count
def main():
    wire=Path('best.json').read_bytes()
    assert hashlib.sha256(wire).hexdigest()=='3ee48af8a2be0b887d118162129c6c21f06d72299cb1989dcdcfd2d15eb24aa9'
    f=json.loads(wire);small=Q(75,1000)
    print('POSITIVE_GRID',small,check(f,small),'roots',720,'remaining',small-Q(691,10000)-Q(45,10000))
    for k in ('H','U'):
        data=json.loads(wire);data[k][-1][0]=-3.
        try:check(data,small)
        except AssertionError:print('REJECT',k)
        else:raise AssertionError('negative endpoint accepted')
if __name__=='__main__':main()
