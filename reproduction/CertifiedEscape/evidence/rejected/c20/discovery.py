import shutil
shutil.copyfile("c20.py","descent.py")
import subprocess,sys,zipfile
with open('down.log','w') as f:
    subprocess.run([sys.executable,'-u','descent.py','c16','c20','.00295'],stdout=f,stderr=subprocess.STDOUT,check=True)
    subprocess.run([sys.executable,'dense.py','c20'],stdout=f,stderr=subprocess.STDOUT,check=True)
with zipfile.ZipFile('c20.zip','w',zipfile.ZIP_DEFLATED) as z:
    for s in ['c20.csv','c20.net','c20.pts','c20.dense','down.log']:z.write(s)
