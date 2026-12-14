import numpy as np,sys
tag=sys.argv[1]
a=np.loadtxt(tag+'.dense')
out=[]
for i,j,x,y,d in a[:512,:5]:
 for m in ([0,1] if d<1 else [0,1,2,3] if d==1 else [2,3]):
    s=(1+d)/3
    arg=d if m<2 else min(1.,1.1*(1-s)/(1-.95*s))
    out.append([int(i),int(j),m,x,y,arg])
np.savetxt(tag+'.probe',out,fmt=['%d']*3+['%.17g']*3)
