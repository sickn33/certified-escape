"""Refine only the terminal bound of networks already globally verified."""
from cert import *
import sys
tags=sys.argv[1:]
with open('fine.csv','w') as f:
 w=csv.writer(f)
 w.writerow(['id','terminal_boxes','ceiling_mm_s'])
 for tag in tags:
    line=invoke(['./refined',tag+'.net'])
    m,b,e=line.split()
    assert float(m)>0 and int(b)==256640
    mm=math.isqrt(int(Q(float(e))*MU/RSOI*10**12))+1
    print(tag,b,mm,flush=True)
    w.writerow([tag,b,mm])
