"""Construct trial launch arcs for ensemble comparisons. No proof decisions."""
from arcinit import *
import gzip,sys,json
from fractions import Fraction as Q
J=[2842,2950,3120,3380,3700,4096]
def refs(k,left,right,count,kind,n=768):
    # The wet member uses an artificial acceleration only in the strict variant.
    loss=4.e-6 if kind!='high' and count>1 else .000030
    if count==1:hi=[left]
    else:hi=np.linspace(left,right,count)
    def fixed(q):return format(q,'.18f')
    curves=[]
    for h in hi:
        T,r,S=shoot(k,h,kind,loss=loss,boost=.0009998)
        t=np.linspace(0,T,n+1)
        X,P,W,A,H,Z=S(t)
        scale=np.hypot(H,Z)
        scale[0]=1;H[0]=1;Z[0]=0
        thrust=b*(1-loss)/(1+h+(b*(T-t)/62.58262 if kind!='high' else 0))
        v2=np.hypot(P,W)
        extra=(.0009998/2 if kind=='accel' else 0)/v2
        f=(W*W-1/X)/X-thrust*H/scale+extra*P
        g=-P*W/X-thrust*Z/scale+extra*W
        row=np.stack([X,P,f,W,g],1)
        knots=[[fixed(j) for j in p] for p in row]
        curves.append([fixed(T),fixed(r),knots])
    return curves
def run():
    out={}
    out['weak']=refs(J[0],0.,.1,5,'real')
    out['strict']=refs(J[0],0.,.1,5,'accel')
    for r,(k,l) in enumerate(zip(J,J[1:])):
        # Power-law margin at the fixed plateau is left unused for the initializations.
        out['late'+str(r)]=refs(k,0.,.23,7,'high')
        extra=np.ceil(1.e6*b*(time[l]-time[k])/(.85*62.58262))/1.e6+.000002
        for u in (10,23):
            h=float(u)/100+extra
            out['real%d_%d'%(u,r)]=[int(round(h*1.e6)),refs(k,h,h,1,'real')]
        print('LAUNCH',k,l,extra,flush=True)
    Path('joins.json.gz').write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0))
if __name__=='__main__':run()
