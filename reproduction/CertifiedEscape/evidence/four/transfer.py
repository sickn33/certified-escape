"""Re-establish strict feasibility after changing a physical inlet before any new descent."""
from report import *
import numpy as np
def transfer(parent,tag):
    a=np.loadtxt(parent)
    path=Path(tag+'.net')
    for stage in range(10,0,-1):
        p=a.copy();p[56:]*=stage*.1
        np.savetxt(path,p[None],fmt='%.17g')
        print('Trial',stage,flush=True)
        try:
            s=evaluate(tag)
        except RuntimeError as err:
            print(err,flush=True)
            continue
        print('Certified scaling',stage,s['hjb_boxes'],s['trace'],flush=True)
        return
    raise RuntimeError('No transfer')
if __name__=='__main__':transfer(*sys.argv[1:])
