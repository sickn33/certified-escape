"""Explore the effect of a second mass layer on reachable auxiliary traces."""
import os
for q in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):os.environ[q]='1'
from segment import *
from pathlib import Path
import sys
route=[1560,1680,1800,1920,2040,2160,2280,2400,2520,2640,2740,2842,2895,2950,3005,3060,3120,3180,3240,3300,3380,3460,3580,3700,3850,4000,4096]
masses=np.r_[0,.003,.008,.015,.025,.04,.055,.075,.10,.13,.16,.19,.23,.26]
def entry(k):
    def compute(N,high=False):
        if high:
            (_,T),r=boundary(k,b/N)
        else:
            (_,T),r,_=dry(k,N)
        return (r*v[k])**2-2/x[k]
    line=[]
    for h in masses:
        try:
            a,d=compute(1+h),compute(1+h,True)
        except Exception as e:
            print('issue',k,h,repr(e),flush=True);a=d=np.nan
        line.append([k,h,a,d])
    print('ROW',k,line[-1],flush=True)
    return line
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(int(sys.argv[1])) as pool:
        out=list(pool.map(entry,route))
    np.savetxt('starts.csv',np.vstack(out))
    print("END",len(out),flush=True)
