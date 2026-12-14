import shutil
shutil.copyfile("c19.py","descent.py")
import subprocess,sys,zipfile
with open('down.log','w') as f:
    subprocess.run([sys.executable,'-u','descent.py','c15','c19','.0010'],stdout=f,stderr=subprocess.STDOUT,check=True)
    subprocess.run([sys.executable,'dense.py','c19'],stdout=f,stderr=subprocess.STDOUT,check=True)
with zipfile.ZipFile('c19.zip','w',zipfile.ZIP_DEFLATED) as z:
    for s in ['c19.csv','c19.net','c19.pts','c19.dense','down.log']:z.write(s)
