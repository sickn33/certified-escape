import os,shutil
os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
shutil.copyfile('c23.py','descent.py')
import subprocess,sys,zipfile
with open('down.log','w') as f:
    subprocess.run([sys.executable,'-u','descent.py','c18','c23','.0011'],stdout=f,stderr=subprocess.STDOUT,check=True)
    subprocess.run([sys.executable,'dense.py','c23'],stdout=f,stderr=subprocess.STDOUT,check=True)
with zipfile.ZipFile('c23.zip','w',zipfile.ZIP_DEFLATED) as z:
    for s in ['c23.csv','c23.net','c23.pts','c23.dense','down.log']:z.write(s)
