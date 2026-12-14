from refine_second import tune
from sections import settings,plane,Q
import numpy as np,math,json
from pathlib import Path
from opt import B,C
def create(i,j):
    model=settings(i)
    t=(j+.1)/256
    x=math.sqrt(1-2*float(model['L'])*t)
    width=x-math.sqrt(1-2*float(model['L'])*(j+1)/256)+2.e-10
    mass=1+B*i/100/C
    row=tune(x,width,mass,1.81)
    return row
if __name__=='__main__':
    rows=json.load(open("first.json"))
    for i,center in [(12,175),(10,173),(8,171),(5,167)]:
        for j in range(center-31,center+30,2):
            rows.append(create(i,j))
        print('new rows',i,len(rows),flush=True)
    Path('generated_second.json').write_text(json.dumps(rows,indent=1)+'\n')
