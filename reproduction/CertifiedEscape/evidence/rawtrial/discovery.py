import shutil
shutil.copyfile('b10.py','descent.py')
import subprocess,sys,zipfile
with open('down.log','w') as f:
    subprocess.run([sys.executable,'-u','descent.py','b08','b10','.012'],stdout=f,stderr=subprocess.STDOUT,check=True)
    subprocess.run([sys.executable,'dense.py','b10'],stdout=f,stderr=subprocess.STDOUT,check=True)
with zipfile.ZipFile('b10.zip','w',zipfile.ZIP_DEFLATED) as z:
    for s in ['b10.csv','b10.net','b10.pts','b10.dense','down.log']:z.write(s)
