from grid import *
d=json.loads(Path('best.json').read_text())
x,z=[list(map(Q,d[k])) for k in ('x','z')]
U=[list(map(Q,r)) for r in d['U']]
y=Q('0.9374204')
j=next(i for i in range(20) if z[i]<=y<z[i+1])
e=evaluate(U,17,j,(1-x[17])/(x[18]-x[17]),(y-z[j])/(z[j+1]-z[j]))
a=math.isqrt(int(e*MU/RSOI*10**18))
print('Grid point floor in micrometres per second',a)
assert a>1735459000
for tag in ['r1','a1','a4']:
    eg=Q(float(Path('results/'+tag+'.trace').read_text().split()[2]))
    print(tag,math.isqrt(int(eg*MU/RSOI*10**12))+1)
