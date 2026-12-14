from shiftopt import *
from pathlib import Path
import numpy as np
tab=[]
for ID,lo,hi in [('08',20,32),('10',32,40),('12',40,48)]:
 rows=[x.split() for x in Path('results/shift-initial.txt').read_text().splitlines() if x.startswith(ID+' ')]
 A=np.array([list(map(float,x[5:11])) for x in rows]+[[0.]*6])
 for j in range(lo,hi):
    i=(j-lo)//4;r=(j-lo)%4/4
    guess=(1-r)*A[i]+r*A[i+1]
    result=run(ID,j/400,guess)
    tab.append([int(ID),j,*result])
 tab.append([int(ID),hi,*[0]*6])
 np.savetxt('results/approx.txt',np.array(tab))
