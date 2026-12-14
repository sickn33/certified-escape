"""Generate candidate certificates and compare correction orders."""
import os
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
import sys,subprocess,zipfile,traceback
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
def task(z):
    j,d=z
    import slp,numpy as np
    x=slp.Search(j,d,5)
    v=x.fit(.000105,.000055)
    if not v:return 'FAILED',d,j
    val,params,it=v
    np.savetxt('candidate/%02d-%d.pol'%(j,d),x.numbers(params))
    return 'READY',d,j,val,it
if __name__=='__main__':
    import sys,scipy,flint,numpy
    print(sys.version,numpy.__version__,scipy.__version__,flint.__version__,flush=True)
    Path('candidate').mkdir(exist_ok=True)
    with ProcessPoolExecutor(max_workers=5) as pool:
        for record in pool.map(task,[(j,d) for j in [40,20,41,32,21,42]+[i for i in range(20,48) if i not in (40,20,41,32,21,42)] for d in [1,2,3]]):
            print(*record,flush=True)
    with zipfile.ZipFile('learn.zip','w',zipfile.ZIP_DEFLATED) as z:
        for f in Path('candidate').glob('*.pol'):z.write(f)
        z.write('learn.log')
